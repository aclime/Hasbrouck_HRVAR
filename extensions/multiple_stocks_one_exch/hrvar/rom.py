"""Best quotes across venues: NASDAQ, the Carteret-shifted rest of market (ROM), and the
burst-ETF NBBO midquotes.

ROM construction (spec: Venue quotes and the Carteret-adjusted rest of market):
  1. shift every non-NASDAQ venue's timestamps, t' = t + delta_v;
  2. merge the shifted venue series in t' order;
  3. ROM bid = max over venues != NASDAQ of the latest bid as of t'; ROM ask = min of the latest asks;
  4. ROM may lock or cross the NASDAQ quote: those intervals are kept, and the share of time
     locked or crossed is recorded.
The burst ETFs use the same construction with NASDAQ included (delta = 0).
"""
from typing import Dict, Iterable, Optional

import numpy as np
import pandas as pd


def best_quote(series: Dict[str, pd.DataFrame], venues: Iterable[str],
               delays_us: Optional[Dict[str, int]] = None) -> pd.DataFrame:
    """Best bid (max) and ask (min) across `venues`, each shifted by its delay.

    Returns DataFrame[t_us, bid, ask]: one row per time at which the best bid or ask changes,
    starting at the first time any venue has a quote."""
    delays_us = delays_us or {}
    venues = [v for v in venues if v in series and len(series[v])]
    if not venues:
        return pd.DataFrame({"t_us": np.zeros(0, np.int64), "bid": [], "ask": []})
    t = np.concatenate([series[v]["t_us"].to_numpy(np.int64) + int(delays_us.get(v, 0)) for v in venues])
    vid = np.concatenate([np.full(len(series[v]), i) for i, v in enumerate(venues)])
    bid = np.concatenate([series[v]["bid"].to_numpy(float) for v in venues])
    ask = np.concatenate([series[v]["ask"].to_numpy(float) for v in venues])
    order = np.argsort(t, kind="stable")
    t, vid, bid, ask = t[order], vid[order], bid[order], ask[order]

    rows = np.arange(len(t))
    best_b = np.full(len(t), -np.inf)
    best_a = np.full(len(t), np.inf)
    for i in range(len(venues)):
        last = np.maximum.accumulate(np.where(vid == i, rows, -1))
        has = last >= 0
        li = np.maximum(last, 0)
        best_b = np.where(has, np.maximum(best_b, bid[li]), best_b)
        best_a = np.where(has, np.minimum(best_a, ask[li]), best_a)
    # several records at one time: the state after the last one counts
    last_at_t = np.append(t[1:] != t[:-1], True)
    t, best_b, best_a = t[last_at_t], best_b[last_at_t], best_a[last_at_t]
    ok = np.isfinite(best_b) & np.isfinite(best_a)
    t, best_b, best_a = t[ok], best_b[ok], best_a[ok]
    keep = np.ones(len(t), bool)
    keep[1:] = (best_b[1:] != best_b[:-1]) | (best_a[1:] != best_a[:-1])
    return pd.DataFrame({"t_us": t[keep], "bid": best_b[keep], "ask": best_a[keep]})


def system_quotes(cfg, series: Dict[str, pd.DataFrame], delays_us: Dict[str, int]) -> Dict[str, pd.DataFrame]:
    """{'Q': NASDAQ quote, 'R': Carteret-shifted ROM} for one symbol. Venues without a delay
    are left out of ROM (the latency step logs why)."""
    from hrvar.venues import nasdaq_venues, other_venues
    q = best_quote(series, nasdaq_venues(cfg, series))
    rom_venues = [v for v in other_venues(cfg, series) if v in delays_us]
    r = best_quote(series, rom_venues, delays_us)
    return {"Q": q, "R": r}


def lock_cross_share(q: pd.DataFrame, r: pd.DataFrame, start_us: int, end_us: int) -> dict:
    """Share of [start, end] during which ROM locks or crosses the NASDAQ quote."""
    t = np.union1d(q["t_us"].to_numpy(), r["t_us"].to_numpy())
    t = np.union1d(t[(t > start_us) & (t < end_us)], [start_us])
    w = np.diff(np.append(t, end_us)).astype(float)

    def at(df, col):
        i = np.searchsorted(df["t_us"].to_numpy(), t, side="right") - 1
        out = np.full(len(t), np.nan)
        out[i >= 0] = df[col].to_numpy()[i[i >= 0]]
        return out

    qb, qa, rb, ra = at(q, "bid"), at(q, "ask"), at(r, "bid"), at(r, "ask")
    ok = ~np.isnan(qb + qa + rb + ra)
    tot = w[ok].sum()
    locked = ((rb == qa) | (ra == qb)) & ok
    crossed = ((rb > qa) | (ra < qb)) & ok
    return {"share_locked": float(w[locked].sum() / tot) if tot else np.nan,
            "share_crossed": float(w[crossed].sum() / tot) if tot else np.nan}


def nbbo_mid_moves(cfg, series: Dict[str, pd.DataFrame], delays_us: Dict[str, int]) -> pd.DataFrame:
    """Carteret-shifted NBBO midquote changes of one burst ETF, NASDAQ included (delta 0).

    Returns DataFrame[t_us, sign, ticks]: each change in the midquote, its direction and its
    size in ticks of 1/2 cent (a midquote moves in half-cent steps)."""
    from hrvar.venues import nasdaq_venues
    d = dict(delays_us)
    for v in nasdaq_venues(cfg, series):
        d[v] = 0
    venues = [v for v in series if v in d]
    nb = best_quote(series, venues, d)
    if len(nb) < 2:
        return pd.DataFrame({"t_us": np.zeros(0, np.int64), "sign": [], "ticks": []})
    mid_px = (np.exp(nb["bid"].to_numpy()) + np.exp(nb["ask"].to_numpy())) / 2
    dm = np.diff(mid_px)
    moved = np.abs(dm) > 1e-9
    ticks = np.round(np.abs(dm[moved]) / 0.005)
    return pd.DataFrame({"t_us": nb["t_us"].to_numpy()[1:][moved], "sign": np.sign(dm[moved]).astype(int),
                         "ticks": ticks})
