"""Per-venue quote step series: each venue's latest valid bid and ask, stored as an event list
of (participant time, log bid, log ask) changes, never as a dense grid."""
from typing import Dict, Iterable

import numpy as np
import pandas as pd


def venue_series(quotes: pd.DataFrame) -> Dict[str, pd.DataFrame]:
    """{venue code: DataFrame[t_us, bid, ask]} with only the records that change bid or ask."""
    out = {}
    for ex, g in quotes.groupby("ex", sort=True):
        t = g["t_us"].to_numpy(np.int64)
        b = g["bid"].to_numpy(float)
        a = g["ask"].to_numpy(float)
        keep = np.ones(len(t), bool)
        keep[1:] = (b[1:] != b[:-1]) | (a[1:] != a[:-1])
        out[str(ex)] = pd.DataFrame({"t_us": t[keep], "bid": b[keep], "ask": a[keep]})
    return out


def n_quote_changes(series: Dict[str, pd.DataFrame], start_us: int, end_us: int) -> Dict[str, int]:
    return {v: int(((s["t_us"] >= start_us) & (s["t_us"] <= end_us)).sum()) for v, s in series.items()}


def venue_name(cfg, code: str) -> str:
    """Venue name from config venue_names ('?' for codes not in the mapping)."""
    return str((cfg.get("venue_names") or {}).get(str(code), "?"))


def unknown_venues(cfg, codes: Iterable[str]) -> list:
    known = {str(k) for k in (cfg.get("venue_names") or {})}
    return sorted({str(c) for c in codes} - known)


def nasdaq_venues(cfg, venues: Iterable[str]) -> list:
    codes = {str(c) for c in cfg["nasdaq_codes"]}
    return [v for v in venues if v in codes]


def other_venues(cfg, venues: Iterable[str]) -> list:
    codes = {str(c) for c in cfg["nasdaq_codes"]}
    return [v for v in venues if v not in codes]
