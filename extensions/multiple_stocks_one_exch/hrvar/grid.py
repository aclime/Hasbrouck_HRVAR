"""Event lists on the estimation grid.

The session is divided into intervals of `resolution_us`. Interval g covers
[g*r, (g+1)*r) microseconds after midnight, and the price in interval g is the last value at or
before the interval's end (as in replication/nbbo.get_price). A price series is stored only as
its change times and levels; nothing is ever built over the full grid (2.25e9 intervals per day
at 10 µs).

"Atoms" are the nonzero price changes of all series merged in time order: (time, series, dp).
Every cross-product in crossprod.py is a sum over atoms or atom pairs.
"""
from dataclasses import dataclass, field
from typing import Dict, List, Sequence

import numpy as np
import pandas as pd


@dataclass
class EventSeries:
    """A step function on the grid: `init` before t[0], then level[k] from t[k] on."""
    name: str
    t: np.ndarray
    level: np.ndarray
    init: float

    def __post_init__(self):
        self.t = np.asarray(self.t, dtype=np.int64)
        self.level = np.asarray(self.level, dtype=np.float64)
        if len(self.t) and np.any(np.diff(self.t) <= 0):
            raise ValueError(f"{self.name}: change times must be strictly increasing")

    def at(self, m: np.ndarray) -> np.ndarray:
        """Level in effect at grid times m."""
        m = np.asarray(m, dtype=np.int64)
        out = np.full(m.shape, self.init, dtype=np.float64)
        if len(self.t):
            i = np.searchsorted(self.t, m, side="right") - 1
            ok = i >= 0
            out[ok] = self.level[i[ok]]
        return out

    @property
    def dp(self) -> np.ndarray:
        prev = np.concatenate(([self.init], self.level[:-1]))
        return self.level - prev


def from_steps(name: str, t_us: np.ndarray, values: np.ndarray, resolution_us: int,
               origin: int) -> EventSeries:
    """Grid a step series given in microseconds.

    origin: the first grid index of the data window (pre-sample start). Changes at or before
    it are folded into `init`. A series with no value by then is back-filled with its first
    value (it contributes no change until its first real change)."""
    t_us = np.asarray(t_us, dtype=np.int64)
    v = np.asarray(values, dtype=np.float64)
    if len(t_us) == 0:
        raise ValueError(f"{name}: no data")
    g = t_us // resolution_us
    last = np.append(g[1:] != g[:-1], True)
    g, v = g[last], v[last]
    before = g <= origin
    init = v[before][-1] if before.any() else v[0]
    g, v = g[~before], v[~before]
    prev = np.concatenate(([init], v[:-1]))
    chg = v != prev
    return EventSeries(name, g[chg], v[chg], float(init))


def shift_series(s: EventSeries, shift: int) -> EventSeries:
    return EventSeries(s.name, s.t + shift, s.level, s.init)


@dataclass
class System:
    """n price series on one grid, plus their merged atoms."""
    series: List[EventSeries]
    resolution_us: int
    names: List[str] = field(init=False)
    atom_t: np.ndarray = field(init=False)
    atom_i: np.ndarray = field(init=False)
    atom_d: np.ndarray = field(init=False)

    def __post_init__(self):
        self.names = [s.name for s in self.series]
        ts, idx, ds = [], [], []
        for i, s in enumerate(self.series):
            d = s.dp
            nz = d != 0
            ts.append(s.t[nz])
            idx.append(np.full(int(nz.sum()), i, dtype=np.int64))
            ds.append(d[nz])
        t = np.concatenate(ts) if ts else np.zeros(0, np.int64)
        i = np.concatenate(idx) if idx else np.zeros(0, np.int64)
        d = np.concatenate(ds) if ds else np.zeros(0)
        order = np.lexsort((i, t))
        self.atom_t, self.atom_i, self.atom_d = t[order], i[order], d[order]

    @property
    def n(self) -> int:
        return len(self.series)

    def levels(self, m: np.ndarray) -> np.ndarray:
        """(len(m), n) price levels at grid times m."""
        m = np.asarray(m, dtype=np.int64)
        return np.column_stack([s.at(m) for s in self.series]) if len(m) else np.zeros((0, self.n))

    def init_levels(self) -> np.ndarray:
        return np.array([s.init for s in self.series])

    def event_counts(self, lo: int, hi: int) -> Dict[str, int]:
        return {s.name: int(((s.t >= lo) & (s.t <= hi)).sum()) for s in self.series}

    def dp_at(self, m: np.ndarray) -> np.ndarray:
        """(len(m), n) price changes at grid times m (zero where no change)."""
        m = np.asarray(m, dtype=np.int64)
        out = np.zeros((len(m), self.n))
        for i, s in enumerate(self.series):
            j = np.searchsorted(s.t, m)
            hit = (j < len(s.t)) & (s.t[np.minimum(j, len(s.t) - 1)] == m) if len(s.t) else np.zeros(len(m), bool)
            if hit.any():
                out[hit, i] = s.dp[j[hit]]
        return out


def build_system(quotes: Dict[str, Dict[str, pd.DataFrame]], symbols: Sequence[str],
                 resolution_us: int, origin: int) -> System:
    """The 12 series in the fixed order: for each symbol, NASDAQ bid, ask, ROM bid, ask.

    quotes: {symbol: {'Q': DataFrame[t_us, bid, ask], 'R': ...}} in log prices."""
    series = []
    for s in symbols:
        for src in ("Q", "R"):
            q = quotes[s][src]
            for side in ("bid", "ask"):
                series.append(from_steps(f"{s}-{src}-{side}", q["t_us"].to_numpy(), q[side].to_numpy(),
                                         resolution_us, origin))
    return System(series, resolution_us)
