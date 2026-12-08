"""Burst regimes (spec: Burst regimes).

Each grid interval is labelled market burst, sector burst or calm, from the participant-time,
Carteret-shifted NBBO midquotes of IVV and VOO (market) and XLK (sector):
  market: IVV and VOO move in the same direction within window_us of each other; onset tau is
          the earlier move; window [tau - pre_us, tau + window_us + post_us]; overlaps merged;
  sector: XLK moves at tau and neither IVV nor VOO moves in the same direction within
          +-window_us; window [tau - pre_us, tau + post_us];
  calm:   everything else. Market overrides sector. An interval gets a label when its end
          falls inside a window. Masked intervals belong to no regime.
The VECM coefficients are estimated once per day (or block); only Omega differs by regime.
Market and sector cross-products are accumulated row by row over their intervals; calm is the
total minus both.
"""
from typing import Dict, Sequence, Tuple

import numpy as np
import pandas as pd

from hrvar.crossprod import ModelSpec, Moments, rows_moments
from hrvar.grid import System

REGIMES = ("all", "calm", "market", "sector")


def _same_dir_within(t_a, s_a, t_b, s_b, w):
    """For each move in a: is there a move in b with the same sign within +-w? Also returns the
    earliest such b time (or a large number)."""
    hit = np.zeros(len(t_a), bool)
    first_b = np.full(len(t_a), np.iinfo(np.int64).max)
    for sign in (-1, 1):
        ia = np.where(s_a == sign)[0]
        tb = t_b[s_b == sign]
        if len(ia) == 0 or len(tb) == 0:
            continue
        lo = np.searchsorted(tb, t_a[ia] - w, "left")
        hi = np.searchsorted(tb, t_a[ia] + w, "right")
        ok = hi > lo
        hit[ia[ok]] = True
        first_b[ia[ok]] = tb[lo[ok]]
    return hit, first_b


def merge_us(windows: np.ndarray) -> np.ndarray:
    if len(windows) == 0:
        return windows.reshape(0, 2)
    w = windows[np.argsort(windows[:, 0], kind="stable")]
    out = [list(w[0])]
    for lo, hi in w[1:]:
        if lo <= out[-1][1]:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return np.array(out, dtype=np.int64)


def detect_bursts(cfg, moves: Dict[str, pd.DataFrame]) -> Dict[str, np.ndarray]:
    """Market and sector burst windows (microseconds after midnight), merged.

    moves: {symbol: DataFrame[t_us, sign, ticks]} from rom.nbbo_mid_moves."""
    bc = cfg["bursts"]
    w, pre, post = int(bc["window_us"]), int(bc["pre_us"]), int(bc["post_us"])
    mt = int(bc.get("min_tick_move", 1))
    mk = cfg["burst_symbols"]["market"]
    sk = cfg["burst_symbols"]["sector"]

    def get(sym):
        m = moves[sym]
        m = m[m["ticks"] >= mt]
        return m["t_us"].to_numpy(np.int64), m["sign"].to_numpy(int)

    # market: pairs of market ETFs (the spec has IVV and VOO)
    market = []
    if len(mk) >= 2:
        (ta, sa), (tb, sb) = get(mk[0]), get(mk[1])
        hit, first_b = _same_dir_within(ta, sa, tb, sb, w)
        onset = np.minimum(ta[hit], first_b[hit])
        market.append(np.column_stack([onset - pre, onset + w + post]))
        hit_b, first_a = _same_dir_within(tb, sb, ta, sa, w)
        onset = np.minimum(tb[hit_b], first_a[hit_b])
        market.append(np.column_stack([onset - pre, onset + w + post]))
    market = merge_us(np.vstack(market)) if market else np.zeros((0, 2), np.int64)

    sector = []
    for sym in sk:
        tx, sx = get(sym)
        any_mkt = np.zeros(len(tx), bool)
        for m in mk:
            tm, sm = get(m)
            hit, _ = _same_dir_within(tx, sx, tm, sm, w)
            any_mkt |= hit
        tau = tx[~any_mkt]
        sector.append(np.column_stack([tau - pre, tau + post]))
    sector = merge_us(np.vstack(sector)) if sector else np.zeros((0, 2), np.int64)
    return {"market": market, "sector": sector}


def windows_to_intervals(windows_us: np.ndarray, resolution_us: int, t0: int, t1: int) -> np.ndarray:
    """Grid intervals g in [t0, t1] whose end, (g + 1) * r, falls inside a window."""
    if len(windows_us) == 0:
        return np.zeros(0, np.int64)
    r = resolution_us
    lo = -(-windows_us[:, 0] // r) - 1          # ceil(lo / r) - 1
    hi = windows_us[:, 1] // r - 1
    lo, hi = np.maximum(lo, t0), np.minimum(hi, t1)
    ok = hi >= lo
    lo, hi = lo[ok], hi[ok]
    if len(lo) == 0:
        return np.zeros(0, np.int64)
    cnt = hi - lo + 1
    starts = np.repeat(lo, cnt)
    offs = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    return np.unique(starts + offs)


def remove_intervals(g: np.ndarray, windows: Sequence[Tuple[int, int]]) -> np.ndarray:
    """Drop grid intervals inside any [A, B] window (masks)."""
    keep = np.ones(len(g), bool)
    for A, B in windows:
        keep &= ~((g >= A) & (g <= B))
    return g[keep]


def regime_intervals(cfg, windows_us: Dict[str, np.ndarray], resolution_us: int, t0: int, t1: int,
                     masks_grid: Sequence[Tuple[int, int]]) -> Dict[str, np.ndarray]:
    """{'market': grid intervals, 'sector': grid intervals}; market wins, masks removed."""
    m = remove_intervals(windows_to_intervals(windows_us["market"], resolution_us, t0, t1), masks_grid)
    s = remove_intervals(windows_to_intervals(windows_us["sector"], resolution_us, t0, t1), masks_grid)
    s = np.setdiff1d(s, m, assume_unique=True)
    return {"market": m, "sector": s}


def interval_moments(sys: System, spec: ModelSpec, mu: np.ndarray, g: np.ndarray) -> Moments:
    """Moments over individual grid intervals (each counted once), built row by row."""
    if len(g) == 0:
        return Moments.zeros(spec)
    return rows_moments(sys, spec, mu, g)


def burst_diagnostics(cfg, day, windows_us: Dict[str, np.ndarray], intervals: Dict[str, np.ndarray],
                      sys: System, t0: int, t1: int, masked_T: float, releases_us: Sequence[int],
                      resolution_us: int) -> Dict[str, pd.DataFrame]:
    """Validation tables for results/diagnostics/bursts_<date>.csv and its plot."""
    r = resolution_us
    T_total = (t1 - t0 + 1) - masked_T
    rows = []
    for name in ("market", "sector"):
        rows.append({"date": str(day), "regime": name, "n_windows": int(len(windows_us[name])),
                     "T_r": int(len(intervals[name])), "time_share": len(intervals[name]) / T_total})
    n_burst = len(intervals["market"]) + len(intervals["sector"])
    rows.append({"date": str(day), "regime": "calm", "n_windows": 0, "T_r": int(T_total - n_burst),
                 "time_share": (T_total - n_burst) / T_total})
    summary = pd.DataFrame(rows)

    # burst onsets per minute
    per_min = []
    for name in ("market", "sector"):
        w = windows_us[name]
        minute = (w[:, 0] // 60_000_000) if len(w) else np.zeros(0, np.int64)
        vc = pd.Series(minute).value_counts().sort_index()
        for mnt, c in vc.items():
            per_min.append({"date": str(day), "regime": name, "minute": int(mnt), "count": int(c)})
    per_min = pd.DataFrame(per_min, columns=["date", "regime", "minute", "count"])

    # releases: burst rate in the 2 minutes after each release vs. the day's median minute rate
    rel = []
    for rt in releases_us:
        for name in ("market", "sector"):
            w = windows_us[name]
            n2 = int(((w[:, 0] >= rt) & (w[:, 0] < rt + 120_000_000)).sum()) if len(w) else 0
            pm = per_min[per_min["regime"] == name]
            all_min = np.arange(t0 * r // 60_000_000, (t1 + 1) * r // 60_000_000)
            counts = pm.set_index("minute")["count"].reindex(all_min, fill_value=0)
            rel.append({"date": str(day), "release_us": int(rt), "regime": name,
                        "rate_per_min_after": n2 / 2.0, "median_rate_per_min": float(counts.median())})
    rel = pd.DataFrame(rel)

    # quote moves of the system symbols inside market windows vs. calm
    at = np.unique(sys.atom_t[(sys.atom_t >= t0) & (sys.atom_t <= t1)])
    in_m = np.isin(at, intervals["market"]).sum()
    in_s = np.isin(at, intervals["sector"]).sum()
    calm_T = T_total - n_burst
    moves = pd.DataFrame([{
        "date": str(day),
        "events_per_interval_market": in_m / max(len(intervals["market"]), 1),
        "events_per_interval_sector": in_s / max(len(intervals["sector"]), 1),
        "events_per_interval_calm": (len(at) - in_m - in_s) / max(calm_T, 1),
    }])
    moves["ratio_market_to_calm"] = moves["events_per_interval_market"] / moves["events_per_interval_calm"]
    return {"summary": summary, "per_minute": per_min, "releases": rel, "moves": moves}
