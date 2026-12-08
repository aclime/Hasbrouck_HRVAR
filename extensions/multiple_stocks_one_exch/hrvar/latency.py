"""Venue latency calibration (spec: Latency calibration).

delta_v is the earliest time after a quote change at venue v that NASDAQ's quotes can respond.
For each symbol, day and non-NASDAQ venue:
  1. fit a 4-variable calibration VECM (NASDAQ bid, ask, v bid, ask; log prices) on a 1 µs grid
     if timestamps allow it (else 10 µs), lags to 50 ms, cointegrating vectors bid - ask on each
     venue and NASDAQ bid - v bid, with the same sparse estimator as the main model;
  2. reduced-form impulse responses of NASDAQ's bid to a unit shock in v's bid and of NASDAQ's
     ask to a unit shock in v's ask, over 0-10 ms, by forward iteration;
  3. average the two; onset h* = first lag at which the response reaches onset_threshold of its
     10 ms value; delta_v(symbol, day) = h* grid steps;
  4. pool: delta_v = median over symbols and days, with dispersion and a flag for venues whose
     estimates range more than 20 µs;
  5. cross-check: for each v quote change that sets a new national best price, the time until
     NASDAQ's quote on that side reaches it (1st and 5th percentiles);
  6. fallback: venues with fewer than 500 quote changes take their data-center group's median
     from venue_site_fallback, or are excluded from ROM. NASDAQ-family venues in Carteret should
     estimate near 0 and are flagged if not.

Lag structure. Lags up to `latency_extra.individual_lags_us` enter one at a time, then doubling
blocks to 50 ms. With pure doubling blocks, lags 65-128 share one coefficient, so a 120 µs onset
would be estimated at the block start (65 µs). This is an implementation choice, recorded in
REPORT.md; test 4 checks it recovers a known 120 µs delay.
"""
from typing import Dict

import numpy as np
import pandas as pd

from hrvar.crossprod import ModelSpec, har_blocks, njit, range_moments, z_mean
from hrvar.grid import System, from_steps
from hrvar.longrun import system_beta
from hrvar.vecm import impulse_response, ols


def calib_spec(cfg, res_us: int) -> ModelSpec:
    lx = cfg["latency_extra"]
    J = int(round(lx["max_lag_ms"] * 1000 / res_us))
    n_ind = max(2, int(round(lx["individual_lags_us"] / res_us)))
    return ModelSpec(system_beta(1), har_blocks(J, min(n_ind, J)))


def choose_resolution(t_us: np.ndarray) -> int:
    """1 µs if participant timestamps carry real microseconds, else 10 µs."""
    t = np.asarray(t_us, dtype=np.int64)
    if len(t) == 0:
        return 10
    share10 = float(np.mean(t % 10 == 0))
    return 1 if share10 < 0.5 else 10


def calibrate_pair(cfg, nq: pd.DataFrame, vq: pd.DataFrame, res_us: int, t0_us: int, t1_us: int) -> dict:
    """Onset delay of NASDAQ's response to venue v. nq, vq: DataFrame[t_us, bid, ask] (log)."""
    spec = calib_spec(cfg, res_us)
    t0, t1 = t0_us // res_us, t1_us // res_us - 1
    origin = t0 - spec.J - 1
    series = [from_steps("Q-bid", nq["t_us"], nq["bid"], res_us, origin),
              from_steps("Q-ask", nq["t_us"], nq["ask"], res_us, origin),
              from_steps("V-bid", vq["t_us"], vq["bid"], res_us, origin),
              from_steps("V-ask", vq["t_us"], vq["ask"], res_us, origin)]
    sys = System(series, res_us)
    mu = z_mean(sys, spec, t0, t1)
    fit = ols(range_moments(sys, spec, mu, t0, t1), spec)
    _, alpha, gam = fit.unpack(spec)
    H = int(round(cfg["latency"]["calib_window_ms"] * 1000 / res_us))
    shocks = np.zeros((4, 2))
    shocks[2, 0] = shocks[3, 1] = 1.0
    P = impulse_response(alpha, spec.beta, gam, spec, H, shocks)
    resp = (P[:, 0, 0] + P[:, 1, 1]) / 2
    return onset(cfg, resp, res_us) | {"cond_WW": fit.cond, "n_events": fit.n_events}


def onset(cfg, resp: np.ndarray, res_us: int) -> dict:
    """Onset of a cumulative response path resp[0 ... H].

    measure 'incremental' (default): first lag whose one-step response reaches onset_threshold
    of the 10 ms cumulative value. measure 'cumulative' (the spec's wording): first lag at which
    the cumulative response reaches it. The error-correction term adds a small response at every
    lag from 1 on, which the cumulative rule integrates: on simulated venues with known delays of
    60, 120 and 350 µs it returned 55, ~103 and 113 µs; the incremental rule returned 59, 120 and
    350 (tests/test_4_latency.py). Both are reported."""
    final = float(resp[-1])
    thr = float(cfg["latency"]["onset_threshold"])
    measure = cfg.get("latency_extra", {}).get("onset_measure", "incremental")
    out = {"resolution_us": res_us, "resp_10ms": final, "onset_measure": measure}
    if not final > 0:
        return out | {"h_star": -1, "delta_us": np.nan, "delta_cumulative_us": np.nan, "delta_incremental_us": np.nan}
    inc = np.diff(resp, prepend=0.0)
    h_inc = int(np.argmax(inc >= thr * final)) if np.any(inc >= thr * final) else -1
    h_cum = int(np.argmax(resp >= thr * final))
    h = h_inc if measure == "incremental" else h_cum
    return out | {"h_star": h, "delta_us": h * res_us if h >= 0 else np.nan,
                  "delta_incremental_us": h_inc * res_us if h_inc >= 0 else np.nan,
                  "delta_cumulative_us": h_cum * res_us}


# -------------------------------------------------------------- event cross-check
@njit(cache=True)
def _time_to_reach(tc, pc, side, tn, pn, horizon):
    """For candidate (time, price) pairs: time until NASDAQ's quote reaches the price
    (bid side: >= price; ask side: <= price), within the horizon; -1 if never."""
    out = np.full(tc.shape[0], -1, np.int64)
    j0 = 0
    for k in range(tc.shape[0]):
        while j0 < tn.shape[0] and tn[j0] < tc[k]:
            j0 += 1
        j = j0
        while j < tn.shape[0] and tn[j] <= tc[k] + horizon:
            if (side[k] > 0 and pn[j, 0] >= pc[k] - 1e-12) or (side[k] < 0 and pn[j, 1] <= pc[k] + 1e-12):
                out[k] = tn[j] - tc[k]
                break
            j += 1
    return out


def crosscheck(series: Dict[str, pd.DataFrame], nasdaq: pd.DataFrame, venue: str, horizon_us: int) -> dict:
    """Event-based delays: v sets a new national best price; how long until NASDAQ gets there."""
    venues = list(series)
    t = np.concatenate([series[v]["t_us"].to_numpy(np.int64) for v in venues])
    vid = np.concatenate([np.full(len(series[v]), i) for i, v in enumerate(venues)])
    bid = np.concatenate([series[v]["bid"].to_numpy(float) for v in venues])
    ask = np.concatenate([series[v]["ask"].to_numpy(float) for v in venues])
    o = np.argsort(t, kind="stable")
    t, vid, bid, ask = t[o], vid[o], bid[o], ask[o]
    rows = np.arange(len(t))
    best_b = np.full(len(t), -np.inf)
    best_a = np.full(len(t), np.inf)
    for i in range(len(venues)):
        last = np.maximum.accumulate(np.where(vid == i, rows, -1))
        has = last >= 0
        li = np.maximum(last, 0)
        best_b = np.where(has, np.maximum(best_b, bid[li]), best_b)
        best_a = np.where(has, np.minimum(best_a, ask[li]), best_a)
    prev_b = np.concatenate(([-np.inf], best_b[:-1]))
    prev_a = np.concatenate(([np.inf], best_a[:-1]))
    iv = venues.index(venue)
    nb = (vid == iv) & (bid > prev_b) & np.isfinite(prev_b)
    na = (vid == iv) & (ask < prev_a) & np.isfinite(prev_a)
    tc = np.concatenate([t[nb], t[na]])
    pc = np.concatenate([bid[nb], ask[na]])
    side = np.concatenate([np.ones(nb.sum(), np.int64), -np.ones(na.sum(), np.int64)])
    o = np.argsort(tc, kind="stable")
    tc, pc, side = tc[o], pc[o], side[o]
    pn = np.column_stack([nasdaq["bid"].to_numpy(float), nasdaq["ask"].to_numpy(float)])
    lat = _time_to_reach(tc, pc, side, nasdaq["t_us"].to_numpy(np.int64), pn, int(horizon_us))
    lat = lat[lat >= 0]
    if len(lat) == 0:
        return {"xc_n": int(len(tc)), "xc_reached": 0, "xc_p1_us": np.nan, "xc_p5_us": np.nan, "xc_p50_us": np.nan}
    return {"xc_n": int(len(tc)), "xc_reached": int(len(lat)),
            "xc_p1_us": float(np.percentile(lat, 1)), "xc_p5_us": float(np.percentile(lat, 5)),
            "xc_p50_us": float(np.percentile(lat, 50))}


# -------------------------------------------------------------- one day, pooling
def calibrate_day(cfg, day, venue_series: Dict[str, Dict[str, pd.DataFrame]], t0_us: int, t1_us: int,
                  log=print) -> pd.DataFrame:
    """One row per (symbol, venue): estimates and cross-check for one day.

    venue_series: {symbol: {venue: DataFrame[t_us, bid, ask]}} (cleaned, log prices)."""
    from hrvar.rom import best_quote
    from hrvar.venues import n_quote_changes, nasdaq_venues, other_venues, venue_name
    lx = cfg["latency_extra"]
    rows = []
    for sym, vs in venue_series.items():
        nq = best_quote(vs, nasdaq_venues(cfg, vs))
        if len(nq) < 2:
            log(f"{day} {sym}: no NASDAQ quotes; skipping latency calibration")
            continue
        res = choose_resolution(np.concatenate([v["t_us"].to_numpy() for v in vs.values()]))
        counts = n_quote_changes(vs, t0_us, t1_us)
        for v in other_venues(cfg, vs):
            row = {"date": str(day), "symbol": sym, "venue": v, "venue_name": venue_name(cfg, v),
                   "n_changes": counts[v]}
            if counts[v] < lx["min_quote_changes"]:
                row.update({"status": "too_few_changes", "delta_us": np.nan})
            else:
                try:
                    row.update(calibrate_pair(cfg, nq, vs[v], res, t0_us, t1_us))
                    row["status"] = "ok" if np.isfinite(row["delta_us"]) else "no_response"
                except Exception as e:          # a singular or degenerate venue is logged, not fatal
                    row.update({"status": f"failed: {type(e).__name__}: {e}", "delta_us": np.nan})
            row.update(crosscheck(vs, nq, v, int(lx["crosscheck_horizon_ms"] * 1000)))
            rows.append(row)
            log(f"{day} {sym} venue {v} ({row['venue_name']}): {row['n_changes']:,} changes, delta={row.get('delta_us')} µs, "
                f"cross-check p1/p5={row.get('xc_p1_us')}/{row.get('xc_p5_us')} µs [{row['status']}]")
    return pd.DataFrame(rows)


def pool(cfg, per_day: pd.DataFrame) -> pd.DataFrame:
    """Frozen venue delays: one row per venue (results/latency.parquet)."""
    from hrvar.venues import venue_name
    lx = cfg["latency_extra"]
    site = {str(k): str(v) for k, v in (cfg["latency"].get("venue_site_fallback") or {}).items()}
    carteret = {str(v) for v in lx.get("carteret_venues", [])}
    ok = per_day[(per_day["status"] == "ok") & np.isfinite(per_day["delta_us"])]
    out = []
    for v in sorted(per_day["venue"].unique()):
        e = ok[ok["venue"] == v]["delta_us"]
        xc = per_day[per_day["venue"] == v]
        row = {"venue": v, "venue_name": venue_name(cfg, v), "n_estimates": int(len(e)), "n_symbol_days": int(len(xc)),
               "xc_p1_us_median": float(xc["xc_p1_us"].median()) if "xc_p1_us" in xc else np.nan,
               "xc_p5_us_median": float(xc["xc_p5_us"].median()) if "xc_p5_us" in xc else np.nan}
        if len(e):
            row.update({"delta_us": float(np.median(e)), "source": "estimated", "min_us": float(e.min()),
                        "max_us": float(e.max()), "iqr_us": float(e.quantile(0.75) - e.quantile(0.25)),
                        "range_flag": bool(e.max() - e.min() > lx["flag_range_us"])})
        else:
            row.update({"delta_us": np.nan, "source": "none", "min_us": np.nan, "max_us": np.nan,
                        "iqr_us": np.nan, "range_flag": False})
        out.append(row)
    out = pd.DataFrame(out)
    # fallback by data-center group, else exclude
    for k, row in out.iterrows():
        if row["source"] != "none":
            continue
        grp = site.get(row["venue"])
        peers = out[(out["source"] == "estimated") & out["venue"].map(lambda x: site.get(x) == grp)] if grp else []
        if grp and len(peers):
            out.loc[k, ["delta_us", "source"]] = [float(peers["delta_us"].median()), f"fallback:{grp}"]
        else:
            out.loc[k, "source"] = "excluded"
    out["carteret_flag"] = out.apply(
        lambda r: r["venue"] in carteret and np.isfinite(r["delta_us"]) and r["delta_us"] > lx["carteret_tolerance_us"],
        axis=1)
    out["crosscheck_gap_us"] = out["delta_us"] - out["xc_p1_us_median"]
    return out


def delays_dict(latency: pd.DataFrame, scale: float = 1.0) -> Dict[str, int]:
    """{venue: delay in µs} for ROM; excluded venues are left out."""
    ok = latency[latency["source"] != "excluded"]
    return {str(r["venue"]): int(round(r["delta_us"] * scale)) for _, r in ok.iterrows() if np.isfinite(r["delta_us"])}
