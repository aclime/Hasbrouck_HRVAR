"""Quote cleaning, halt checks and log prices (spec: Data and cleaning).

Rules, in the spec's order:
  1. symbols with an empty suffix (applied in the SQL pull);
  2. drop records without a participant timestamp (share logged per venue);
  3. drop cancelled quotes and quotes whose condition isn't firm and regular;
  4. drop one-sided/invalid quotes (bid <= 0 or ask <= 0) and quotes crossed within one venue
     (bid >= ask); locked or crossed quotes across venues are kept;
  5. drop venues in exclude_venue_codes;
  6. sort by participant time (microseconds, then the part_time_nano offset), then sequence
     number; within one venue and microsecond the last record wins;
  7. keep 09:44:50 to 16:00:00. Each venue's last quote before 09:44:50 is carried in at
     09:44:50 so that every venue has a defined quote from the start of the pre-sample
     (an implementation assumption, recorded in REPORT.md).
Prices are natural logs after cleaning.
"""
from dataclasses import dataclass, field
from typing import Dict, List

import numpy as np
import pandas as pd

from hrvar.config import US_PER_S, hms_to_us, session_us


@dataclass
class CleanResult:
    symbol: str
    quotes: pd.DataFrame                  # t_us (int64), ex (str), bid, ask (log prices)
    steps: List[dict] = field(default_factory=list)       # rows for the cleaning diagnostics
    halts: List[str] = field(default_factory=list)        # reasons to drop the day
    plan: str = ""                                         # CTA or UTP (quote-condition codes)
    unknown_venues: List[str] = field(default_factory=list)
    condition_counts: Dict[str, int] = field(default_factory=dict)
    indicator_values: Dict[str, Dict[str, int]] = field(default_factory=dict)


def clean_quotes(cfg, raw: pd.DataFrame, symbol: str) -> CleanResult:
    cc = cfg["cleaning"]
    start_us, end_us, _ = session_us(cfg)
    pre_us = hms_to_us(cc["presample_start"])
    res = CleanResult(symbol, pd.DataFrame())
    df = raw.copy()
    df["ex"] = df["ex"].astype(str)
    from hrvar.venues import unknown_venues
    res.unknown_venues = unknown_venues(cfg, df["ex"].unique())

    def step(name, keep):
        dropped = df.loc[~keep, "ex"].value_counts()
        total = df["ex"].value_counts()
        for ex, n in total.items():
            res.steps.append({"symbol": symbol, "step": name, "venue": ex, "n_before": int(n),
                              "n_dropped": int(dropped.get(ex, 0)),
                              "share_dropped": float(dropped.get(ex, 0) / n) if n else 0.0})
        return df.loc[keep]

    # halts: read the indicator columns on the raw rows inside the session
    res.halts += _halt_reasons(cfg, df, start_us, end_us)
    for col in list(cc.get("halt_indicators", {})) + ["natl_bbo_luld", "luld_bbo_indicator"]:
        if col in df:
            res.indicator_values[col] = {str(k): int(v) for k, v in df[col].astype(str).value_counts().items()}

    df = step("2_missing_part_time", df["part_time_us"].notna())
    cancel_col = cc.get("cancel_column")
    keep = pd.Series(True, index=df.index)
    if cancel_col and cancel_col in df:
        keep &= df[cancel_col].astype(str).str.strip() == ""
    if "qu_cond" in df:
        cond = df["qu_cond"].astype(str).str.strip()
        res.plan = quote_plan(cfg, symbol)
        res.condition_counts = {str(k): int(v) for k, v in cond.value_counts().items()}
        keep &= cond.isin(kept_conditions(cfg, symbol))
    df = step("3_cancel_or_condition", keep)
    with np.errstate(invalid="ignore"):
        valid = (df["bid"] > 0) & (df["ask"] > 0) & (df["bid"] < df["ask"])
    df = step("4_invalid_or_crossed_within_venue", valid.fillna(False))
    df = step("5_excluded_venue", ~df["ex"].isin([str(v) for v in cfg["exclude_venue_codes"]]))

    df = df.assign(t_us=df["part_time_us"].astype(np.int64))
    # participant time, then its nanosecond offset (part_time_nano, when pulled), then sequence number
    sort_cols = ["t_us"] + [c for c in ("part_time_nano", "qu_seqnum") if c in df]
    df = df.sort_values(sort_cols, kind="stable")
    n0 = len(df)
    df = df.drop_duplicates(subset=["ex", "t_us"], keep="last")
    res.steps.append({"symbol": symbol, "step": "6_same_venue_same_time", "venue": "*",
                      "n_before": n0, "n_dropped": n0 - len(df),
                      "share_dropped": (n0 - len(df)) / n0 if n0 else 0.0})

    # 7. window, with each venue's prevailing quote carried in at the pre-sample start
    # The seed is stamped 1 s before the pre-sample start so that, even after a venue's
    # Carteret shift, it lands before the first lagged interval and only sets initial levels.
    before = df[df["t_us"] < pre_us]
    seed = before.groupby("ex", sort=False).tail(1).assign(t_us=pre_us - US_PER_S)
    inside = df[(df["t_us"] >= pre_us) & (df["t_us"] <= end_us)]
    out = pd.concat([seed, inside]).sort_values(sort_cols, kind="stable")
    res.steps.append({"symbol": symbol, "step": "7_window", "venue": "*", "n_before": len(df),
                      "n_dropped": len(df) - len(inside), "share_dropped":
                      (len(df) - len(inside)) / len(df) if len(df) else 0.0})

    out = pd.DataFrame({"t_us": out["t_us"].to_numpy(np.int64), "ex": out["ex"].to_numpy(str),
                        "bid": np.log(out["bid"].to_numpy(float)),
                        "ask": np.log(out["ask"].to_numpy(float))})
    res.quotes = out.reset_index(drop=True)
    gap = max_quote_gap_s(out["t_us"].to_numpy(), start_us, end_us)
    if gap > cc["max_quote_gap_s"]:
        res.halts.append(f"{symbol}: {gap:.0f} s with no quote from any venue (backstop > "
                         f"{cc['max_quote_gap_s']} s)")
    return res


def quote_plan(cfg, symbol: str) -> str:
    """'UTP' (NASDAQ-listed) or 'CTA' (NYSE/Arca-listed): which quote-condition codes apply."""
    plans = cfg["cleaning"].get("quote_plan") or {}
    if symbol not in plans:
        raise KeyError(f"{symbol}: no entry in cleaning.quote_plan (UTP for NASDAQ-listed, CTA otherwise)")
    return str(plans[symbol])


def kept_conditions(cfg, symbol: str) -> List[str]:
    keep = cfg["cleaning"]["keep_quote_conditions"]
    if isinstance(keep, dict):
        keep = keep[quote_plan(cfg, symbol)]
    return [str(c) for c in keep]


def condition_name(cfg, plan: str, code: str) -> str:
    if code == "":
        return "(blank)"
    return str(((cfg["cleaning"].get("quote_condition_names") or {}).get(plan) or {}).get(code, "?"))


def _halt_reasons(cfg, df, start_us, end_us) -> List[str]:
    out = []
    t = df["part_time_us"].fillna(df["time_m_us"])
    inside = (t >= start_us) & (t <= end_us)
    for col, codes in (cfg["cleaning"].get("halt_indicators") or {}).items():
        if col not in df:      # reported by the caller (indicator_values is empty)
            continue
        hit = inside & df[col].astype(str).str.strip().isin([str(c) for c in codes])
        if hit.any():
            first = int(t[hit].min())
            out.append(f"{df['sym_root'].iloc[0] if 'sym_root' in df else ''}: {col} in {codes} "
                       f"({int(hit.sum())} records, first at {first / US_PER_S:.0f} s after midnight)")
    return out


def max_quote_gap_s(t_us: np.ndarray, start_us: int, end_us: int) -> float:
    """Longest stretch inside [start, end] with no quote from any venue."""
    t = np.sort(t_us[(t_us >= start_us) & (t_us <= end_us)])
    pts = np.concatenate(([start_us], t, [end_us]))
    return float(np.diff(pts).max() / US_PER_S) if len(pts) > 1 else float((end_us - start_us) / US_PER_S)


def clean_day(cfg, raws: Dict[str, pd.DataFrame]) -> Dict[str, CleanResult]:
    return {s: clean_quotes(cfg, raw, s) for s, raw in raws.items()}
