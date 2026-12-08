"""One trading day: data, ROM, grid, cross-products by block and regime, OLS, long-run impacts,
information-share bounds and within-day confidence intervals.

    python -m hrvar.run_day --date YYYY-MM-DD [--resolution-us 100] [--tag proto100]
(from extensions/multiple_stocks_one_exch), or `cross_stock.py run-day ...` from the repo root.

Every stage caches its output so a failed day can resume: raw quotes (io_taq), and each block's
moment matrices (cache/moments/<date>_<tag>/). The day's moments are the sum of its blocks'
(z is demeaned with the day mean throughout; with an intercept in every regression this
changes only the intercepts).

Outputs (results root = $OUT_DIR/results in a batch job, else <extension>/results):
    days/<date>/<tag>/is_day.parquet        rows of is_daily.parquet for this day
    days/<date>/<tag>/estimates.parquet     every (scope, regime, price, group) bound
    days/<date>/<tag>/status.json           used / dropped (halt) and why
    diagnostics/<date>_<tag>/...            event counts, cleaning, delays, lock/cross, model
                                            checks, regimes, bursts, masked time, timings
"""
import argparse
import json
import resource
import sys
import time
import traceback
from datetime import date
from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd

import hrvar  # noqa: F401  (sets sys.path)
from hrvar.config import US_PER_S, cache_dir, diagnostics_dir, latency_file, load_config, results_dir, session_us


class Stages:
    """Wall time and peak memory per stage."""

    def __init__(self, log):
        self.rows, self.log, self._t = [], log, None

    def __call__(self, name):
        self._name, self._t = name, time.perf_counter()
        return self

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        wall = time.perf_counter() - self._t
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak_mb = peak / 1e6 if sys.platform == "darwin" else peak / 1e3
        self.rows.append({"stage": self._name, "wall_s": round(wall, 2), "peak_rss_mb": round(peak_mb, 1)})
        self.log(f"  [{self._name}] {wall:.1f} s, peak memory {peak_mb:,.0f} MB")


# ------------------------------------------------------------------- data stages
def venue_series_day(cfg, day: date, log=print):
    """Cleaned per-venue series for every symbol, plus cleaning diagnostics and halt reasons."""
    from hrvar.clean import clean_quotes
    from hrvar.io_taq import all_symbols, pull_quotes
    from hrvar.venues import venue_series
    out, steps, conds, halts, indicators = {}, [], [], [], {}
    for sym in all_symbols(cfg):
        raw = pull_quotes(cfg, day, sym, log)
        cr = clean_quotes(cfg, raw, sym)
        out[sym] = venue_series(cr.quotes)
        steps += cr.steps
        from hrvar.clean import condition_name, kept_conditions
        kept = kept_conditions(cfg, sym)
        conds += [{"symbol": sym, "plan": cr.plan, "qu_cond": k, "name": condition_name(cfg, cr.plan, k),
                   "kept": k in kept, "n": v} for k, v in cr.condition_counts.items()]
        if cr.unknown_venues:
            log(f"{day} {sym}: WARNING venue code(s) {cr.unknown_venues} not in config venue_names; "
                f"check them and add to venue_names (and exclude_venue_codes if they are not exchanges)")
        halts += cr.halts
        indicators[sym] = cr.indicator_values
        log(f"{day} {sym}: {len(raw):,} raw -> {len(cr.quotes):,} clean quotes on {len(out[sym])} venues")
    for sym, ind in indicators.items():
        if not ind:
            log(f"{day} {sym}: no halt-indicator column in the pull; halts rely on the {cfg['cleaning']['max_quote_gap_s']} s gap backstop")
    from hrvar.venues import venue_name
    steps = pd.DataFrame(steps)
    if len(steps):
        steps.insert(steps.columns.get_loc("venue") + 1, "venue_name",
                     [venue_name(cfg, v) if v != "*" else "" for v in steps["venue"]])
    return out, steps, pd.DataFrame(conds), halts, indicators


def load_delays(cfg, scale: float = 1.0, log=print) -> Dict[str, int]:
    from hrvar.latency import delays_dict
    path = latency_file(cfg)
    if not path.exists():
        raise FileNotFoundError(f"{path} not found: run latency calibration and `pool-latency` first")
    lat = pd.read_parquet(path)
    excl = lat.loc[lat["source"] == "excluded", "venue"].tolist()
    if excl:
        log(f"venues excluded from ROM (no usable delay): {excl}")
    return delays_dict(lat, scale)


def build_day_system(cfg, day: date, resolution_us: int, log=print, delays: Optional[Dict[str, int]] = None,
                     placebo: Optional[Dict[str, float]] = None, vs=None):
    """The 12-series System on the grid and everything needed around it."""
    from hrvar.crossprod import blocks_from_config
    from hrvar.grid import build_system
    from hrvar.rom import lock_cross_share, nbbo_mid_moves, system_quotes
    if vs is None:
        vs = venue_series_day(cfg, day, log)[0]
    delays = delays if delays is not None else load_delays(cfg, log=log)
    start_us, end_us, pre_us = session_us(cfg)
    r = int(resolution_us)
    J = int(round(cfg["max_lag_s"] * US_PER_S / r))
    t0, t1 = start_us // r, end_us // r - 1
    origin = t0 - J - 1
    quotes, lockx = {}, []
    for sym in cfg["system_symbols"]:
        qr = system_quotes(cfg, vs[sym], delays)
        if placebo and sym in placebo:
            sh = int(round(placebo[sym] * US_PER_S))
            qr = {k: v.assign(t_us=v["t_us"] + sh) for k, v in qr.items()}
        quotes[sym] = qr
        lockx.append({"date": str(day), "symbol": sym, **lock_cross_share(qr["Q"], qr["R"], start_us, end_us)})
    sys_ = build_system(quotes, cfg["system_symbols"], r, origin)
    moves = {s: nbbo_mid_moves(cfg, vs[s], delays) for s in cfg["burst_symbols"]["market"] + cfg["burst_symbols"]["sector"]}
    info = {"t0": t0, "t1": t1, "J": J, "origin": origin, "resolution_us": r,
            "blocks": blocks_from_config(cfg["har_blocks"], J), "lock_cross": pd.DataFrame(lockx),
            "moves": moves}
    return sys_, info


def mask_windows_grid(masks_us, r: int, t0: int, t1: int):
    """Intervals whose end falls inside each mask, as [A, B] grid windows."""
    out = []
    for lo, hi, why in masks_us:
        A, B = max(-(-lo // r) - 1, t0), min(hi // r - 1, t1)
        if B >= A:
            out.append((int(A), int(B), lo, hi, why))
    return out


# ------------------------------------------------------------------ estimation
def fit_scope(M_all, M_reg: Dict[str, object], spec, cfg, groups, group_names, prices):
    """OLS, long run and bounds for one scope (the day or a block). Returns (rows, checks)."""
    from hrvar.infoshare import bounds
    from hrvar.longrun import long_run, system_beta_perp
    from hrvar.vecm import is_pd, ols, regime_omega
    fit = ols(M_all, spec)
    c, alpha, gam = fit.unpack(spec)
    lr = long_run(alpha, gam, spec, system_beta_perp(len(prices)), 4)
    omegas = {"all": fit.Omega}
    for k, M in M_reg.items():
        omegas[k] = regime_omega(M, fit.G) if M.T > 0 else np.full_like(fit.Omega, np.nan)
    tr = {"all": (M_all.T, M_all.n_events), **{k: (M.T, M.n_events) for k, M in M_reg.items()}}
    rows, pd_ok = [], {}
    for reg, om in omegas.items():
        pd_ok[reg] = is_pd(om)
        T_r, n_ev = tr[reg]
        if not pd_ok[reg]:
            for p in prices:
                for g in group_names:
                    rows.append({"regime": reg, "price": p, "group": g, "lower": np.nan, "upper": np.nan,
                                 "midpoint": np.nan, "sigma2_w": np.nan, "T_r": T_r, "n_events": n_ev, "omega_pd": False})
            continue
        for b in bounds(lr.psi, om, groups, group_names, prices):
            rows.append({"regime": reg, **b, "T_r": T_r, "n_events": n_ev, "omega_pd": True})
    checks = {"cond_WW": fit.cond, **lr.checks(), "omega_pd": pd_ok,
              "psi": {p: lr.psi[i].tolist() for i, p in enumerate(prices)}}
    return rows, checks


def run_day(cfg, day: date, tag: str = "main", out_dir: Optional[Path] = None, log=print,
            placebo: Optional[Dict[str, float]] = None, delta_scale: float = 1.0) -> Optional[pd.DataFrame]:
    from hrvar.calendar import day_info
    from hrvar.ci import block_bounds
    from hrvar.crossprod import ModelSpec, Moments, pair_count, range_moments, window_rows_moments, z_mean
    from hrvar.infoshare import system_groups
    from hrvar.longrun import system_beta
    from hrvar.regimes import burst_diagnostics, detect_bursts, interval_moments, regime_intervals

    res_root = results_dir(cfg, out_dir)
    day_dir = res_root / "days" / f"{day}" / tag
    day_dir.mkdir(parents=True, exist_ok=True)
    diag = diagnostics_dir(cfg, out_dir) / f"{day}_{tag}"
    diag.mkdir(parents=True, exist_ok=True)
    st = Stages(log)
    r = int(cfg["resolution_us"])
    log(f"=== {day} tag={tag} resolution={r} µs max_lag={cfg['max_lag_s']} s blocks={cfg['har_blocks']} "
        f"burst window={cfg['bursts']['window_us']} µs delta x{delta_scale} placebo={placebo}")

    dinfo = day_info(cfg, day)
    with st("data"):
        vs, steps, conds, halts, indicators = venue_series_day(cfg, day, log)
        steps.to_csv(diag / "clean_steps.csv", index=False)
        conds.to_csv(diag / "quote_conditions.csv", index=False)
        (diag / "halt_indicators.json").write_text(json.dumps(indicators, indent=1))
    if halts:
        status = {"date": str(day), "status": "dropped", "reason": "halt: " + " | ".join(halts)}
        (day_dir / "status.json").write_text(json.dumps(status, indent=1))
        log(f"{day}: DROPPED ({status['reason']})")
        return None

    with st("rom_and_grid"):
        delays = load_delays(cfg, delta_scale, log)
        from hrvar.venues import venue_name
        pd.DataFrame([{"venue": v, "venue_name": venue_name(cfg, v), "delta_us": d} for v, d in delays.items()]) \
            .to_csv(diag / "delays_used.csv", index=False)
        sys_, info = build_day_system(cfg, day, r, log, delays, placebo, vs)
        t0, t1, J = info["t0"], info["t1"], info["J"]
        spec = ModelSpec(system_beta(3), info["blocks"])
        info["lock_cross"].to_csv(diag / "lock_cross.csv", index=False)
        ev = sys_.event_counts(t0, t1)
        pd.DataFrame([{"date": str(day), "series": k, "events_in_session": v} for k, v in ev.items()]) \
            .to_csv(diag / "event_counts.csv", index=False)
        n_pairs = pair_count(sys_, t0, t1, J)
        log(f"{len(sys_.atom_t):,} price changes; event pairs within {cfg['max_lag_s']} s: {n_pairs:,} "
            f"(ordered; {n_pairs // 2:,} unordered); {spec.m} regressors per equation, B={spec.B}")
        if n_pairs / 2 > float(cfg["estimation"]["pair_warn_threshold"]):
            log(f"WARNING: {n_pairs // 2:,} event pairs exceeds {cfg['estimation']['pair_warn_threshold']:.1e}; "
                f"consider a shorter max_lag_s for this run")

    with st("regimes"):
        mwin = mask_windows_grid(dinfo.masks, r, t0, t1)
        masks = [(A, B) for A, B, *_ in mwin]
        masked_T = sum(B - A + 1 for A, B in masks)
        pd.DataFrame([{"date": str(day), "mask": why, "start_us": lo, "end_us": hi,
                       "grid_intervals": B - A + 1, "seconds": (B - A + 1) * r / US_PER_S}
                      for A, B, lo, hi, why in mwin]
                     or [{"date": str(day), "mask": "", "grid_intervals": 0, "seconds": 0.0}]) \
            .to_csv(diag / "masked_time.csv", index=False)
        windows = detect_bursts(cfg, info["moves"])
        intervals = regime_intervals(cfg, windows, r, t0, t1, masks)
        releases = [lo + int(cfg["events"]["mask_pre_min"] * 60 * US_PER_S) for lo, _, _ in dinfo.masks]
        bd = burst_diagnostics(cfg, day, windows, intervals, sys_, t0, t1, masked_T, releases, r)
        bursts_csv = res_root / "diagnostics" / f"bursts_{day}{'' if tag == 'main' else '_' + tag}.csv"
        pd.concat([bd["summary"].assign(table="regime_time"),
                   bd["moves"].assign(table="quote_moves"),
                   bd["releases"].assign(table="releases")], ignore_index=True).to_csv(bursts_csv, index=False)
        bd["per_minute"].to_csv(diag / "bursts_per_minute.csv", index=False)
        _burst_plot(bd, day, diag / "bursts.png")

    # ---- cross-products per block (cached), regimes per block
    K = int(cfg["ci"]["n_blocks"])
    blocks = block_bounds(t0, t1, K)
    # the cache key covers everything that changes the moments, so a changed setting never
    # reuses stale blocks
    import hashlib
    key = json.dumps({"r": r, "J": J, "blocks": spec.blocks, "K": K, "delays": delays, "placebo": placebo,
                      "bursts": cfg["bursts"], "masks": masks, "session": cfg["session"],
                      "symbols": cfg["system_symbols"], "cleaning": cfg["cleaning"]}, sort_keys=True, default=str)
    mom_dir = cache_dir(cfg) / "moments" / f"{day}_{tag}_{hashlib.sha1(key.encode()).hexdigest()[:10]}"
    mom_dir.mkdir(parents=True, exist_ok=True)
    mu = z_mean(sys_, spec, t0, t1)
    block_M = []
    with st("cross_products"):
        for k, (a, b) in enumerate(blocks):
            paths = {x: mom_dir / f"block{k}_{x}.npz" for x in ("all", "market", "sector")}
            if all(p.exists() for p in paths.values()):
                Ms = {x: Moments.from_npz(p) for x, p in paths.items()}
                log(f"block {k}: moments from cache")
            else:
                t_b = time.perf_counter()
                M = range_moments(sys_, spec, mu, a, b)
                bm = [(max(A, a), min(B, b)) for A, B in masks if B >= a and A <= b]
                if bm:
                    M = M - window_rows_moments(sys_, spec, mu, bm, int(cfg["estimation"]["burst_dense_max_intervals"]))
                Ms = {"all": M}
                for reg in ("market", "sector"):
                    g = intervals[reg]
                    Ms[reg] = interval_moments(sys_, spec, mu, g[(g >= a) & (g <= b)])
                for x, p in paths.items():
                    Ms[x].to_npz(p)
                log(f"block {k} [{a}, {b}]: T={M.T:,.0f}, events={M.n_events:,}, "
                    f"market T={Ms['market'].T:,.0f}, sector T={Ms['sector'].T:,.0f} ({time.perf_counter() - t_b:.0f} s)")
            Ms["calm"] = Ms["all"] - Ms["market"] - Ms["sector"]
            block_M.append(Ms)

    with st("estimation"):
        group_names, groups = system_groups(cfg["system_symbols"])
        prices = list(cfg["system_symbols"])
        day_M = {x: sum((bm[x] for bm in block_M[1:]), block_M[0][x]) for x in ("all", "market", "sector", "calm")}
        rows, checks = fit_scope(day_M["all"], {x: day_M[x] for x in ("calm", "market", "sector")},
                                 spec, cfg, groups, group_names, prices)
        est = [dict(scope="day", **x) for x in rows]
        block_checks = []
        for k, bm in enumerate(block_M):
            try:
                brow, bchk = fit_scope(bm["all"], {x: bm[x] for x in ("calm", "market", "sector")},
                                       spec, cfg, groups, group_names, prices)
                est += [dict(scope=f"block{k}", **x) for x in brow]
                block_checks.append({"block": k, **{kk: vv for kk, vv in bchk.items() if kk != "psi"}})
            except Exception as e:
                log(f"block {k}: estimation failed ({type(e).__name__}: {e}); dropped from the CIs")
                block_checks.append({"block": k, "error": f"{type(e).__name__}: {e}"})
        est = pd.DataFrame(est)
        est.insert(0, "date", str(day))
        est.to_parquet(day_dir / "estimates.parquet", index=False)
        checks.update({"date": str(day), "tag": tag, "n_pairs_ordered": n_pairs, "regressors": spec.m,
                       "blocks_lag": [list(b) for b in spec.blocks], "blocks": block_checks})
        (diag / "model_checks.json").write_text(json.dumps(checks, indent=1, default=float))
        log(f"day fit: cond(W'W)={checks['cond_WW']:.3g}, alpha singular values min/max="
            f"{min(checks['alpha_singular_values']):.3g}/{max(checks['alpha_singular_values']):.3g}, "
            f"C rows equal: {checks['C_rows_equal']} (max rel diff {max(checks['C_rows_max_rel_diff']):.2e}), "
            f"Omega PD: {checks['omega_pd']}")
        isd = day_intervals(cfg, est)
        isd["is_flagged"] = bool(dinfo.flags)
        isd["flag_reason"] = "; ".join(dinfo.flags)
        isd["tag"] = tag
        isd.to_parquet(day_dir / "is_day.parquet", index=False)

    pd.DataFrame(st.rows).assign(date=str(day), tag=tag).to_csv(diag / "timing.csv", index=False)
    (day_dir / "status.json").write_text(json.dumps({"date": str(day), "status": "used", "reason": "",
                                                    "flags": dinfo.flags}, indent=1))
    log(f"=== {day} {tag} done")
    return isd


def day_intervals(cfg, est: pd.DataFrame) -> pd.DataFrame:
    """is_daily rows for one day: full-day point estimates with block SEs and t intervals."""
    from hrvar.ci import block_se, interval, t_mult
    ec = cfg["estimation"]
    levels = cfg["ci"]["levels"]
    day = est[est["scope"] == "day"]
    blk = est[est["scope"] != "day"]
    ok_blk = blk[(blk["n_events"] >= ec["min_events_per_block"]) & blk["omega_pd"]]
    out = []
    for _, r in day.iterrows():
        sel = ok_blk[(ok_blk["regime"] == r["regime"]) & (ok_blk["price"] == r["price"]) & (ok_blk["group"] == r["group"])]
        row = {k: r[k] for k in ("date", "regime", "price", "group", "lower", "upper", "midpoint",
                                 "sigma2_w", "T_r", "n_events")}
        se = {}
        for stat in ("lower", "upper", "midpoint"):
            se[stat], k_used = block_se(sel[stat].tolist(), ec["min_blocks_for_se"])
        row.update({"se_lower": se["lower"], "se_upper": se["upper"], "se_mid": se["midpoint"],
                    "n_blocks_used": int(k_used)})
        clipped = False
        for lev in levels:
            lo, hi, c = interval(r["midpoint"], se["midpoint"], lev, k_used)
            row[f"ci{int(round(lev * 100))}_lo"], row[f"ci{int(round(lev * 100))}_hi"] = lo, hi
            clipped |= c
        if np.isfinite(se["lower"]) and k_used >= 2:
            m95 = t_mult(0.95, k_used - 1)
            lo_raw, hi_raw = r["lower"] - m95 * se["lower"], r["upper"] + m95 * se["upper"]
            clipped |= lo_raw < 0 or hi_raw > 1
            row["lower_ci95_lo"], row["upper_ci95_hi"] = max(lo_raw, 0.0), min(hi_raw, 1.0)
        else:
            row["lower_ci95_lo"] = row["upper_ci95_hi"] = np.nan
        row["clipped"] = bool(clipped)
        out.append(row)
    return pd.DataFrame(out)


def _burst_plot(bd, day, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    pm = bd["per_minute"]
    fig, ax = plt.subplots(figsize=(8, 3))
    colors = {"market": "#2a6fdb", "sector": "#d9822b"}
    for reg in ("market", "sector"):
        s = pm[pm["regime"] == reg]
        if len(s):
            hours = s["minute"].to_numpy() / 60
            ax.plot(hours, s["count"].to_numpy(), lw=1, color=colors[reg], label=f"{reg} bursts")
    for _, rr in bd["releases"].drop_duplicates("release_us").iterrows():
        ax.axvline(rr["release_us"] / 3.6e9, color="#888", lw=0.8, ls="--")
    ax.set_xlabel("Hour of day (ET)")
    ax.set_ylabel("Bursts per minute")
    ax.set_title(f"Burst onsets per minute, {day} (dashed: releases)", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- calibration
def calibrate(cfg, day: date, out_dir: Optional[Path] = None, log=print) -> pd.DataFrame:
    """Latency calibration for one day (also screens the day for halts)."""
    from hrvar.latency import calibrate_day
    res_root = results_dir(cfg, out_dir)
    diag = diagnostics_dir(cfg, out_dir) / f"{day}_calibration"
    diag.mkdir(parents=True, exist_ok=True)
    vs, steps, conds, halts, indicators = venue_series_day(cfg, day, log)
    steps.to_csv(diag / "clean_steps.csv", index=False)
    conds.to_csv(diag / "quote_conditions.csv", index=False)
    (diag / "halt_indicators.json").write_text(json.dumps(indicators, indent=1))
    from hrvar.venues import venue_name
    venues = [{"symbol": s, "venue": v, "venue_name": venue_name(cfg, v), "n_quote_changes": len(df)}
              for s, d in vs.items() for v, df in d.items()]
    pd.DataFrame(venues).to_csv(diag / "venue_codes.csv", index=False)
    status_dir = res_root / "day_status"
    status_dir.mkdir(parents=True, exist_ok=True)
    status = {"date": str(day), "status": "dropped" if halts else "used",
              "reason": ("halt: " + " | ".join(halts)) if halts else ""}
    (status_dir / f"{day}.json").write_text(json.dumps(status, indent=1))
    start_us, end_us, _ = session_us(cfg)
    rows = calibrate_day(cfg, day, {s: vs[s] for s in cfg["system_symbols"]}, start_us, end_us - 1, log)
    lat_dir = res_root / "latency_days"
    lat_dir.mkdir(parents=True, exist_ok=True)
    rows.to_parquet(lat_dir / f"{day}.parquet", index=False)
    log(f"{day}: calibration rows written ({len(rows)}); day status: {status['status']} {status['reason']}")
    return rows


# --------------------------------------------------------------------- CLI
def parse_overrides(a) -> dict:
    ov = {}
    if getattr(a, "resolution_us", None):
        ov["resolution_us"] = a.resolution_us
    if getattr(a, "max_lag_s", None):
        ov["max_lag_s"] = a.max_lag_s
    if getattr(a, "blocks", None):
        ov["har_blocks"] = a.blocks
    if getattr(a, "burst_window_us", None):
        ov.setdefault("bursts", {})["window_us"] = a.burst_window_us
    if getattr(a, "n_blocks", None):
        ov.setdefault("ci", {})["n_blocks"] = a.n_blocks
    return ov


def add_run_day_args(p):
    p.add_argument("--date", type=date.fromisoformat, nargs="+", required=True)
    p.add_argument("--tag", default="main", help="label for this run's outputs (default main)")
    p.add_argument("--resolution-us", type=int, help="grid resolution (default config resolution_us)")
    p.add_argument("--max-lag-s", type=float, help="maximum lag in seconds (default config max_lag_s)")
    p.add_argument("--blocks", choices=["doubling", "finer"], help="HAR block scheme")
    p.add_argument("--burst-window-us", type=int, help="burst window_us (sensitivity: 100)")
    p.add_argument("--n-blocks", type=int, help="intraday blocks for the CIs (default 8)")
    p.add_argument("--delta-scale", type=float, default=1.0, help="scale every venue delay (sensitivity 0.5, 1.5)")
    p.add_argument("--placebo-shift", default=None, help="e.g. NVDA:5 shifts NVDA's quotes 5 s later")
    p.add_argument("--output-dir", type=Path, default=None)
    p.add_argument("--config", type=Path, default=argparse.SUPPRESS)


def cmd_run_day(a, log=print) -> int:
    cfg = load_config(getattr(a, "config", None), parse_overrides(a))
    placebo = None
    if a.placebo_shift:
        s, sec = a.placebo_shift.split(":")
        placebo = {s: float(sec)}
    failed = []
    for d in a.date:
        try:
            run_day(cfg, d, a.tag, a.output_dir, log, placebo, a.delta_scale)
        except Exception:
            log(f"FAILED {d}:\n{traceback.format_exc()}")
            failed.append(str(d))
    if failed:
        log(f"failed days: {failed}")
    return 1 if failed else 0


def main(argv=None):
    p = argparse.ArgumentParser(description="Run one day of the cross-stock information-share estimation")
    add_run_day_args(p)
    sys.exit(cmd_run_day(p.parse_args(argv)))


if __name__ == "__main__":
    main()
