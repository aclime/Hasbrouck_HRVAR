"""Combine days: results/is_daily.parquet, results/summary_10day.csv, results/days_used.csv,
figures and REPORT.md. Also pools the latency calibration into results/latency.parquet.

Day outputs are read from the extension's own results/ (local runs) and from fetched WRDS jobs
(output/<stage>/<job id>/results/). When a date appears more than once for a tag, the most
recently written copy wins.
"""
import json
from datetime import date
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from hrvar import EXT_DIR
from hrvar.config import figures_dir, latency_file, results_dir, to_date


def result_roots(cfg) -> List[Path]:
    roots = [EXT_DIR / cfg["output"]["results_dir"]]
    roots += sorted((EXT_DIR / "output").glob("*/*/results"))
    return [r for r in roots if r.exists()]


def _latest(paths: List[Path], key) -> Dict:
    out = {}
    for p in paths:
        k = key(p)
        if k not in out or p.stat().st_mtime > out[k].stat().st_mtime:
            out[k] = p
    return out


# -------------------------------------------------------------------- latency
def pool_latency(cfg, log=print) -> pd.DataFrame:
    from hrvar.latency import pool
    files = _latest([f for r in result_roots(cfg) for f in (r / "latency_days").glob("*.parquet")], lambda p: p.stem)
    if not files:
        raise FileNotFoundError("no latency_days/*.parquet found: run calibration (and fetch the jobs) first")
    per_day = pd.concat([pd.read_parquet(f) for f in files.values()], ignore_index=True)
    lat = pool(cfg, per_day)
    out = latency_file(cfg)
    out.parent.mkdir(parents=True, exist_ok=True)
    lat.to_parquet(out, index=False)
    diag = results_dir(cfg) / "diagnostics"
    diag.mkdir(parents=True, exist_ok=True)
    per_day.to_csv(diag / "latency_by_day.csv", index=False)
    lat.to_csv(diag / "latency_pooled.csv", index=False)
    log(f"pooled {len(per_day)} symbol-day-venue estimates over {len(files)} day(s) -> {out}")
    log(lat[["venue", "venue_name", "delta_us", "source", "n_estimates", "min_us", "max_us", "range_flag",
             "carteret_flag", "xc_p1_us_median", "xc_p5_us_median"]].to_string(index=False))
    return lat


# ---------------------------------------------------------------------- days
def halt_drops(cfg) -> Dict[date, str]:
    """Days found to have halts (from calibration or estimation runs)."""
    out = {}
    for r in result_roots(cfg):
        for f in list((r / "day_status").glob("*.json")) + list((r / "days").glob("*/*/status.json")):
            s = json.loads(f.read_text())
            if s.get("status") == "dropped":
                out[to_date(s["date"])] = s["reason"]
    return out


def write_days(cfg, log=print) -> pd.DataFrame:
    from hrvar.calendar import select_days
    table, notes = select_days(cfg, halt_drops(cfg))
    path = results_dir(cfg) / "days_used.csv"
    table.to_csv(path, index=False)
    for n in notes:
        log(n)
    used = table[table["status"] == "used"]["date"].tolist()
    log(f"{len(used)} usable days: {', '.join(str(d) for d in used)} -> {path}")
    return table


def collect(cfg, tag: str = "main") -> pd.DataFrame:
    files = _latest([f for r in result_roots(cfg) for f in (r / "days").glob(f"*/{tag}/is_day.parquet")],
                    lambda p: p.parent.parent.name)
    if not files:
        return pd.DataFrame()
    return pd.concat([pd.read_parquet(f) for f in files.values()], ignore_index=True).sort_values(
        ["date", "regime", "price", "group"]).reset_index(drop=True)


def diagnostics_table(cfg, tag: str = "main") -> pd.DataFrame:
    rows = []
    for r in result_roots(cfg):
        for f in (r / "diagnostics").glob(f"*_{tag}/model_checks.json"):
            c = json.loads(f.read_text())
            rows.append({"date": c["date"], "cond_WW": c["cond_WW"],
                         "alpha_sv_min": min(c["alpha_singular_values"]),
                         "C_rows_max_rel_diff": max(c["C_rows_max_rel_diff"]),
                         "C_rows_equal": c["C_rows_equal"],
                         **{f"omega_pd_{k}": v for k, v in c["omega_pd"].items()},
                         "event_pairs": c.get("n_pairs_ordered", np.nan) / 2})
    return pd.DataFrame(rows).drop_duplicates("date", keep="last").sort_values("date") if rows else pd.DataFrame()


def _read_diag_csv(cfg, tag, name):
    frames = []
    for r in result_roots(cfg):
        for f in (r / "diagnostics").glob(f"*_{tag}/{name}"):
            frames.append(pd.read_csv(f))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


# -------------------------------------------------------------------- summary
def summary_10day(cfg, isd: pd.DataFrame) -> pd.DataFrame:
    from hrvar.ci import newey_west_mean
    from hrvar.plots import requested_series
    syms = cfg["system_symbols"]
    lags = int(cfg["estimation"]["nw_lags"])
    rows = []
    for stock, other in ((syms[0], syms[1]), (syms[1], syms[0])):
        for group, label in requested_series(stock, other):
            for regime in ("calm", "all", "market", "sector"):
                s = isd[(isd["price"] == stock) & (isd["group"] == group) & (isd["regime"] == regime)].sort_values("date")
                m, se = newey_west_mean(s["midpoint"].to_numpy(float), lags)
                rows.append({"stock": stock, "series": label, "group": group, "regime": regime,
                             "n_days": int(s["midpoint"].notna().sum()), "mean_midpoint": m,
                             "nw_se": se, "nw_lags": lags,
                             "mean_lower": s["lower"].mean(), "mean_upper": s["upper"].mean(),
                             "note": "indicative only (few days)"})
    return pd.DataFrame(rows)


def aggregate(cfg, tag: str = "main", log=print):
    from hrvar.plots import all_figures
    res = results_dir(cfg)
    days = write_days(cfg, log)
    isd = collect(cfg, tag)
    if isd.empty:
        raise FileNotFoundError(f"no day results for tag {tag!r}; run run-day (and fetch the jobs) first")
    used = {str(d) for d in days.loc[days["status"] == "used", "date"]}
    extra = sorted(set(isd["date"]) - used)
    if extra:
        log(f"note: results exist for days not in the current day list (kept out): {extra}")
        isd = isd[isd["date"].isin(used)]
    missing = sorted(used - set(isd["date"]))
    if missing:
        log(f"WARNING: no {tag} results yet for {missing}")
    name = "is_daily" if tag == "main" else f"is_daily_{tag}"
    isd.to_parquet(res / f"{name}.parquet", index=False)
    isd.to_csv(res / f"{name}.csv", index=False)
    summ = summary_10day(cfg, isd)
    summ.to_csv(res / ("summary_10day.csv" if tag == "main" else f"summary_10day_{tag}.csv"), index=False)
    if tag == "main":
        figs = all_figures(cfg, isd, figures_dir(cfg))
        write_report(cfg, days, isd, summ, log)
    else:                                    # e.g. the prototype: figures/<tag>/
        fdir = figures_dir(cfg) / tag
        fdir.mkdir(parents=True, exist_ok=True)
        figs = all_figures(cfg, isd, fdir)
    log(f"{len(isd)} rows -> {res / (name + '.parquet')}; {len(figs)} figure files")
    return isd


# --------------------------------------------------------------------- report
ASSUMPTIONS = [
    "TAQ quotes come from WRDS `taqm_YYYY.cqm_YYYYMMDD`, pulled with the `wrds` package; times are participant timestamps (`part_time`) at microsecond precision.",
    "Each venue's last quote before 09:44:50 is carried in (stamped 1 s earlier) so every venue has a defined quote from the start of the pre-sample. The spec keeps records from 09:44:50 only.",
    "Quote conditions kept: `R` only, by plan (`cleaning.keep_quote_conditions`): UTP codes for AAPL and NVDA (NASDAQ-listed), CTA codes for SPY, IVV, VOO and XLK (Daily TAQ Client Spec v4.0). Any non-empty `qu_cancel` drops a quote. Per-condition counts with names are in diagnostics (`quote_conditions.csv`).",
    "Venue codes D (ADF), E and S (CTS) are dropped; Q (NASDAQ-C) and T (NASDAQ-A,B) are NASDAQ. Codes not in `venue_names` are logged as warnings.",
    "Halts: `secstat_ind` code `2` (verify the code list in the Daily TAQ Client Spec), plus the 60 s no-quote backstop. `natl_bbo_luld` and `luld_bbo_indicator` values are recorded in diagnostics (`halt_indicators.json`) but don't drop days.",
    "Quotes are ordered by `part_time` (microseconds), then the `part_time_nano` offset, then `qu_seqnum`; within one venue and microsecond the last record wins.",
    "NASDAQ = venue codes in `nasdaq_codes`; when several are present, NASDAQ's quote is the best across them.",
    "z is demeaned with the day mean in the day fit and in every block. With an intercept in each regression this changes only the intercepts; it makes the day's moments exactly the sum of its blocks'.",
    "Block sums of S(k) use exact trapezoid weights over each block pair's lag range (the spec's C2 identity with a local origin), avoiding cancellation in global prefix sums.",
    "Edge terms: lag moments are anchored on the first event of each pair inside the sample, so y'x needs no correction and x'x is corrected exactly over the 10 s at each end.",
    "Latency calibration: lags up to 1 ms enter individually, then doubling blocks to 50 ms. Pure doubling blocks lump lags 65-128 µs together and smear the onset.",
    "Latency onset: measured on the one-step (incremental) response reaching 5% of the 10 ms cumulative response. The spec's cumulative rule is biased early by the error-correction drift (simulated 120 µs and 350 µs delays came out at ~103 µs and 113 µs); both estimates are recorded.",
    "Calibration uses the whole 09:45-16:00 session without the intraday release masks.",
    "Omega for the `all` regime is the OLS covariance (divisor T - m); regime covariances use divisor T_r. Shares are scale-free, so the divisor does not affect them.",
    "Burst ETF moves: any change in the Carteret-shifted NBBO midquote (half-cent steps), NASDAQ included with delay 0.",
    "Within-day SE: standard deviation (ddof 1) of the block estimates over sqrt(K_used); t multipliers use K_used - 1 degrees of freedom.",
]

CAVEATS = [
    "**No futures data.** E-mini quotes are not in TAQ. The burst regimes and SPY stand in for the market factor, so calm-regime cross-stock shares are less contaminated by market-wide news, not free of it.",
    "**XLK contains AAPL and NVDA.** Sector-burst windows partly reflect the two stocks' own news; sector-regime shares are descriptive.",
    "**Within-NASDAQ terms** (B-Q into m_A) avoid cross-venue clock and latency differences. They are still affected by NASDAQ's message sequencing across symbols and by both stocks reacting to the same news at once.",
    "**ROM terms** rely on the estimated venue delays, which are a physical lower bound on reaction time, not a typical reaction time. See the delay-scaling sensitivity (x0.5, x1.5) below.",
    "**Bounds are not uncertainty.** The lower-to-upper range reflects within-interval correlation the data can't attribute; the confidence intervals reflect sampling error.",
    "**The HAR block scheme is a modelling choice.** See the finer-block sensitivity run below.",
    "**Intraday-block SEs** probably understate uncertainty (volatility persists across blocks), K = 8 gives rough intervals, and with 10 days the across-day summary is indicative only.",
    "**Unconditional within regime.** Each regime's Omega averages over everything inside that regime, and the lag coefficients are shared across regimes by construction.",
]


def _md(df: pd.DataFrame, floatfmt="{:.4g}") -> str:
    if df.empty:
        return "_(none)_"
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else floatfmt.format(v))
    cols = list(d.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in d.iterrows():
        lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def _tag_comparison(cfg, tags: List[str]) -> pd.DataFrame:
    from hrvar.plots import requested_series
    syms = cfg["system_symbols"]
    rows = []
    for tag in ["main"] + tags:
        isd = collect(cfg, tag)
        if isd.empty:
            continue
        for stock, other in ((syms[0], syms[1]), (syms[1], syms[0])):
            for group, label in requested_series(stock, other):
                s = isd[(isd["price"] == stock) & (isd["group"] == group) & (isd["regime"] == "calm")]
                rows.append({"run": tag, "days": ", ".join(sorted(s["date"].unique())), "stock": stock,
                             "group": group, "calm midpoint (mean)": s["midpoint"].mean(),
                             "calm lower": s["lower"].mean(), "calm upper": s["upper"].mean()})
    return pd.DataFrame(rows)


def write_report(cfg, days: pd.DataFrame, isd: pd.DataFrame, summ: pd.DataFrame, log=print):
    from hrvar.config import latency_file
    L = ["# Cross-stock information shares at 10 µs: run report", ""]
    used = days[days["status"] == "used"]
    L += [f"Resolution {cfg['resolution_us']} µs, maximum lag {cfg['max_lag_s']} s, "
          f"HAR blocks `{cfg['har_blocks']}`, {cfg['ci']['n_blocks']} intraday blocks for the CIs. "
          f"System: {', '.join(cfg['system_symbols'])}; bursts from "
          f"{', '.join(cfg['burst_symbols']['market'])} (market) and {', '.join(cfg['burst_symbols']['sector'])} (sector).", ""]
    L += ["## Days", "", f"{len(used)} days used. Every candidate day and the reason for each exclusion:", ""]
    L += [_md(days[["date", "status", "in_original_range", "reason", "is_flagged", "flag_reason", "masks"]]), ""]
    if not days["in_original_range"].all():
        L += [f"**The date range was extended past {cfg['dates']['end']}** to reach {cfg['dates']['target_days']} usable days.", ""]

    L += ["## Assumptions made by this implementation", ""] + [f"- {a}" for a in ASSUMPTIONS] + [""]

    lf = latency_file(cfg)
    if lf.exists():
        lat = pd.read_parquet(lf)
        L += ["## Venue delays (frozen in results/latency.parquet)", "",
              _md(lat[["venue", "venue_name", "delta_us", "source", "n_estimates", "min_us", "max_us", "range_flag",
                       "carteret_flag", "xc_p1_us_median", "xc_p5_us_median"]]), "",
              "`range_flag`: estimates range more than 20 µs across days. `carteret_flag`: a NASDAQ-family "
              "Carteret venue whose delay is not near 0. `xc_*`: event-based cross-check percentiles; the onset "
              "should sit near them.", ""]

    L += ["## 10-day summary (Newey-West SE, 2 lags; indicative only)", "",
          _md(summ[summ["regime"] == "calm"][["stock", "series", "n_days", "mean_midpoint", "nw_se",
                                               "mean_lower", "mean_upper"]]), "",
          "All regimes are in `results/summary_10day.csv`.", ""]

    dt = diagnostics_table(cfg)
    if not dt.empty:
        L += ["## Model checks by day", "", _md(dt), ""]
    lx = _read_diag_csv(cfg, "main", "lock_cross.csv")
    if not lx.empty:
        L += ["## Share of time ROM locks or crosses NASDAQ", "", _md(lx), ""]
    tm = _read_diag_csv(cfg, "main", "timing.csv")
    if not tm.empty:
        L += ["## Wall time and peak memory", "",
              _md(tm.groupby("stage")[["wall_s", "peak_rss_mb"]].agg(["mean", "max"]).reset_index()
                  .set_axis(["stage", "wall_s mean", "wall_s max", "peak MB mean", "peak MB max"], axis=1)), ""]

    other_tags = sorted({p.parent.name for r in result_roots(cfg) for p in (r / "days").glob("*/*/is_day.parquet")} - {"main"})
    if other_tags:
        L += ["## Placebo and sensitivity runs", "",
              "Calm-regime means of the three plotted series, by run. The placebo shifts NVDA's quotes 5 s later: "
              "NVDA's shares in AAPL's efficient price should fall to near zero. AAPL's shares in NVDA's need not, "
              "because AAPL then leads NVDA by 5 s, inside the 10 s lag window (use a shift beyond the maximum lag "
              "for that direction).", "",
              _md(_tag_comparison(cfg, other_tags)), ""]
    else:
        L += ["## Placebo and sensitivity runs", "", "_Not run yet._ See the README for the commands "
              "(placebo, 100 µs prototype, finer blocks, burst window 100 µs, delay scaling x0.5 / x1.5).", ""]

    L += ["## Caveats", ""] + [f"- {c}" for c in CAVEATS] + [""]
    path = EXT_DIR / cfg["output"].get("report", "REPORT.md")
    path.write_text("\n".join(L), encoding="utf-8")
    log(f"wrote {path}")
