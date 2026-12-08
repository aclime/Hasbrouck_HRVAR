"""Day selection, events.csv actions, intraday masks and flags.

Days come from a date range plus the hand-curated events.csv. Each event drops a day, masks an
intraday window, or flags the day. The range is extended one trading day at a time until
`dates.target_days` usable days remain (at most `dates.max_extend_days` beyond `dates.end`).
Days dropped later for halts (found in the data) are passed in as `extra_drops` and trigger
the same extension.

Claude Code applies events.csv; it never adds events on its own.
"""
from dataclasses import dataclass, field
from datetime import date, timedelta
from typing import Dict, List, Optional, Tuple

import pandas as pd

from hrvar import EXT_DIR
from hrvar.config import US_PER_S, hms_to_us, session_us, to_date

# Fallback when pandas_market_calendars isn't installed: NYSE full holidays and early closes.
NYSE_HOLIDAYS = {
    2025: ["2025-01-01", "2025-01-09", "2025-01-20", "2025-02-17", "2025-04-18", "2025-05-26",
           "2025-06-19", "2025-07-04", "2025-09-01", "2025-11-27", "2025-12-25"],
    2026: ["2026-01-01", "2026-01-19", "2026-02-16", "2026-04-03", "2026-05-25", "2026-06-19",
           "2026-07-03", "2026-09-07", "2026-11-26", "2026-12-25"],
    2027: ["2027-01-01", "2027-01-18", "2027-02-15", "2027-03-26", "2027-05-31", "2027-06-18",
           "2027-07-05", "2027-09-06", "2027-11-25", "2027-12-24"],
}
NYSE_EARLY_CLOSES = {
    2025: ["2025-07-03", "2025-11-28", "2025-12-24"],
    2026: ["2026-11-27", "2026-12-24"],
    2027: ["2027-11-26"],
}


class NeedUserInput(RuntimeError):
    """Raised where the spec says ASK: the pipeline stops and the user decides."""


def trading_days(start: date, end: date) -> pd.DataFrame:
    """NYSE sessions from start to end: columns date, early_close, source."""
    try:
        import pandas_market_calendars as mcal
        nyse = mcal.get_calendar("NYSE")
        sched = nyse.schedule(start_date=start, end_date=end)
        if sched.empty:
            return pd.DataFrame(columns=["date", "early_close", "source"])
        early = nyse.early_closes(sched).index
        out = pd.DataFrame({"date": [d.date() for d in sched.index]})
        out["early_close"] = [pd.Timestamp(d) in early for d in out["date"]]
        out["source"] = "pandas_market_calendars"
        return out
    except ImportError:
        pass
    years = range(start.year, end.year + 1)
    missing = [y for y in years if y not in NYSE_HOLIDAYS]
    if missing:
        raise NeedUserInput(f"No hard-coded NYSE holidays for {missing}; install pandas_market_calendars.")
    hol = {to_date(d) for y in years for d in NYSE_HOLIDAYS[y]}
    early = {to_date(d) for y in years for d in NYSE_EARLY_CLOSES.get(y, [])}
    days, d = [], start
    while d <= end:
        if d.weekday() < 5 and d not in hol:
            days.append(d)
        d += timedelta(days=1)
    return pd.DataFrame({"date": days, "early_close": [d in early for d in days],
                         "source": "hard-coded NYSE list"})


def load_events(cfg) -> pd.DataFrame:
    path = EXT_DIR / cfg["events"]["file"]
    ev = pd.read_csv(path, dtype=str, keep_default_na=False)
    ev["date"] = ev["date"].map(to_date)
    ev["time"] = ev["time"].str.strip()
    ev["tier"] = pd.to_numeric(ev["tier"], errors="coerce")
    bad = set(ev["action"]) - {"drop_day", "drop_day_and_next", "mask", "flag"}
    if bad:
        raise ValueError(f"{path}: unknown action(s) {sorted(bad)}")
    return ev


def third_friday(year: int, month: int) -> date:
    d = date(year, month, 15)
    return d + timedelta(days=(4 - d.weekday()) % 7)


@dataclass
class DayInfo:
    date: date
    status: str = "used"                 # used | dropped
    reasons: List[str] = field(default_factory=list)
    flags: List[str] = field(default_factory=list)
    masks: List[Tuple[int, int, str]] = field(default_factory=list)   # (start_us, end_us, reason)


def _rule_actions(cfg, d: date) -> List[Tuple[str, str]]:
    """(action, reason) from auto_rules for one trading day."""
    rules = cfg["events"].get("auto_rules", {}) or {}
    out = []
    if d == third_friday(d.year, d.month):
        if d.month in (3, 6, 9, 12):
            act = rules.get("quad_witching", "none")
            if act and act != "none":
                out.append((act, "quad witching (auto rule)"))
        else:
            act = rules.get("monthly_opex", "none")
            if act and act != "none":
                out.append((act, "monthly options expiration (auto rule)"))
    return out


def classify_days(cfg, days: pd.DataFrame, events: pd.DataFrame,
                  extra_drops: Optional[Dict[date, str]] = None) -> Dict[date, DayInfo]:
    """Apply half-days, dates.exclude, events.csv and auto_rules to each trading day."""
    extra_drops = extra_drops or {}
    session_start, _, _ = session_us(cfg)
    excl = {to_date(x) for x in (cfg["dates"].get("exclude") or [])}
    tdays = list(days["date"])
    nxt = {tdays[i]: tdays[i + 1] for i in range(len(tdays) - 1)}
    info = {d: DayInfo(d) for d in tdays}

    for _, row in days.iterrows():
        if row["early_close"]:
            info[row["date"]].reasons.append("half-day (early close)")
    for d in excl:
        if d in info:
            info[d].reasons.append("dates.exclude in config.yaml")
    ecfg = cfg["events"]
    pre_rule = (ecfg.get("auto_rules") or {}).get("pre_session_tier2", "none")
    for _, e in events.iterrows():
        d, label = e["date"], f"{e['event']} ({e['source']})"
        if e["action"] == "drop_day":
            if d in info:
                info[d].reasons.append(f"event: {label}")
        elif e["action"] == "drop_day_and_next":
            if d in info:
                info[d].reasons.append(f"event: {label}")
            # the reaction day is the next NYSE session after the report date, wherever it falls
            n = nxt.get(d)
            if n is None:
                after = trading_days(d + timedelta(days=1), d + timedelta(days=10))["date"]
                n = after.iloc[0] if len(after) else None
            if n is not None and n in info:
                info[n].reasons.append(f"event (reaction day): {label}")
        elif e["action"] == "flag":
            if d in info:
                info[d].flags.append(label)
        elif e["action"] == "mask":
            if d not in info:
                continue
            if not e["time"]:
                raise ValueError(f"mask event without a time: {label}")
            t = hms_to_us(e["time"])
            if t < session_start and pre_rule == "drop_day" and e["tier"] == 2:
                info[d].reasons.append(f"pre-session tier-2 release: {label}")
                continue
            lo = t - int(ecfg["mask_pre_min"] * 60 * US_PER_S)
            hi = t + int((ecfg["mask_post_min"] * 60 + ecfg["lag_buffer_s"]) * US_PER_S)
            info[d].masks.append((lo, hi, label))
    for d in tdays:
        for act, why in _rule_actions(cfg, d):
            if act == "drop_day":
                info[d].reasons.append(why)
            elif act == "flag" and not any("witching" in f.lower() for f in info[d].flags):
                info[d].flags.append(why)
    for d, why in extra_drops.items():
        if d in info:
            info[d].reasons.append(why)
    for d in tdays:
        info[d].masks = merge_windows(info[d].masks)
        if info[d].reasons:
            info[d].status = "dropped"
    return info


def merge_windows(windows: List[Tuple[int, int, str]]) -> List[Tuple[int, int, str]]:
    out = []
    for lo, hi, why in sorted(windows):
        if out and lo <= out[-1][1]:
            plo, phi, pwhy = out[-1]
            out[-1] = (plo, max(phi, hi), pwhy if why in pwhy else f"{pwhy}; {why}")
        else:
            out.append((lo, hi, why))
    return out


def select_days(cfg, extra_drops: Optional[Dict[date, str]] = None) -> Tuple[pd.DataFrame, List[str]]:
    """The final day list. Returns (table, notes). Raises NeedUserInput past max_extend_days.

    table columns: date, status (used | dropped | extension), reason, is_flagged, flag_reason,
    n_masks, masked_minutes."""
    dc = cfg["dates"]
    start, end = to_date(dc["start"]), to_date(dc["end"])
    target, max_ext = int(dc["target_days"]), int(dc["max_extend_days"])
    events = load_events(cfg)
    # look far enough ahead for the extension (calendar days, generous)
    horizon = trading_days(start, end + timedelta(days=3 * max_ext + 10))
    info = classify_days(cfg, horizon, events, extra_drops)
    in_range = [d for d in horizon["date"] if d <= end]
    after = [d for d in horizon["date"] if d > end]
    used = [d for d in in_range if info[d].status == "used"]
    notes, extended = [], []
    k = 0
    while len(used) < target:
        if k >= max_ext or k >= len(after):
            raise NeedUserInput(
                f"Only {len(used)} usable days after extending {k} trading day(s) past {end}; "
                f"max_extend_days={max_ext}. Choose a new range or relax the exclusions.")
        d = after[k]
        extended.append(d)
        if info[d].status == "used":
            used.append(d)
        k += 1
    if extended:
        notes.append(f"Extended the end date from {end} to {extended[-1]} ({len(extended)} trading day(s)) "
                     f"to reach {target} usable days.")
    rows = []
    for d in in_range + extended:
        i = info[d]
        rows.append({"date": d, "status": "used" if d in used else "dropped",
                     "in_original_range": d <= end,
                     "reason": "; ".join(i.reasons), "is_flagged": bool(i.flags),
                     "flag_reason": "; ".join(i.flags), "n_masks": len(i.masks),
                     "masked_minutes": sum(hi - lo for lo, hi, _ in i.masks) / 60e6,
                     "masks": "; ".join(f"{_fmt(lo)}-{_fmt(hi)} {why}" for lo, hi, why in i.masks)})
    return pd.DataFrame(rows), notes


def day_info(cfg, d: date) -> DayInfo:
    """Masks and flags for one day (whatever its status)."""
    days = trading_days(d - timedelta(days=7), d + timedelta(days=7))
    info = classify_days(cfg, days, load_events(cfg))
    if d not in info:
        raise ValueError(f"{d} is not an NYSE trading day")
    return info[d]


def _fmt(us: int) -> str:
    s = us // US_PER_S
    return f"{s // 3600:02d}:{(s // 60) % 60:02d}:{s % 60:02d}"
