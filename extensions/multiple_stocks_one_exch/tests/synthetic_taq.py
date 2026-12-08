"""Synthetic TAQ quotes in the cqm layout, for a dry run of the whole pipeline without WRDS.

Six symbols share a market factor (SPY, IVV, VOO and part of AAPL/NVDA/XLK) and a sector factor
(XLK, AAPL, NVDA). Each news jump originates at one venue; every other venue learns it after its
own physical delay to that venue (NASDAQ 'Q' at 0, others from DELAYS_US). Quotes also have
spread-only updates. Some records are cancelled, non-regular or crossed so cleaning has work.

    python tests/synthetic_taq.py --cache-dir DIR --dates 2026-09-17 2026-09-18
writes DIR/raw/<SYM>_<YYYYMMDD>.parquet exactly where io_taq.pull_quotes looks.
"""
import argparse
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

DELAYS_US = {"Q": 0, "B": 3, "Z": 95, "K": 100, "P": 190, "N": 190, "V": 430}
PRICES = {"AAPL": 230.0, "NVDA": 180.0, "SPY": 660.0, "IVV": 663.0, "VOO": 606.0, "XLK": 280.0}
LOAD = {"SPY": (1.0, 0.0, 0.2), "IVV": (1.0, 0.0, 0.2), "VOO": (1.0, 0.0, 0.2),
        "XLK": (0.6, 0.6, 0.4), "AAPL": (0.4, 0.4, 1.0), "NVDA": (0.4, 0.5, 1.0)}   # market, sector, own
T_START, T_END = 34_440_000_000, 57_610_000_000          # 09:34 to 16:00:10 in µs


def _jumps(rng, rate, n_seconds):
    n = rng.poisson(rate * n_seconds)
    t = np.sort(rng.integers(T_START, T_END, n))
    return t, rng.choice([-1, 1], n)


def symbol_quotes(rng, sym, mkt, sec, rate_own=1.5, rate_spread=2.0):
    span = (T_END - T_START) / 1e6
    lm, ls, lo = LOAD[sym]
    own_t, own_s = _jumps(rng, rate_own * lo, span)
    parts_t, parts_s = [own_t], [own_s]
    for (ft, fs), w in ((mkt, lm), (sec, ls)):
        take = rng.random(len(ft)) < w
        parts_t.append(ft[take] + rng.integers(0, 40, take.sum()))
        parts_s.append(fs[take])
    jt, js = np.concatenate(parts_t), np.concatenate(parts_s)
    o = np.argsort(jt, kind="stable")
    jt, js = jt[o], js[o]
    venues = list(DELAYS_US)
    origin = rng.choice(len(venues), len(jt), p=[0.3] + [0.7 / (len(venues) - 1)] * (len(venues) - 1))
    tick = 0.01
    rows = []
    for vi, v in enumerate(venues):
        # news reaches v from the originating venue through Carteret: delay(origin) + delay(v),
        # zero at the origin itself (NASDAQ's own delay is 0)
        d_origin = np.array([DELAYS_US[venues[o_]] for o_ in origin])
        delay = np.where(origin == vi, 0, d_origin + DELAYS_US[v])
        known = jt + delay + rng.integers(0, 4, len(jt))
        o = np.argsort(known, kind="stable")
        tk, lev = known[o], PRICES[sym] + tick * np.cumsum(js[o])
        ns = rng.poisson(rate_spread * span)
        ts = np.sort(rng.integers(T_START, T_END, ns))
        t_all = np.concatenate([tk, ts])
        o = np.argsort(t_all, kind="stable")
        t_all = t_all[o]
        lev_all = pd.Series(np.concatenate([lev, np.full(ns, np.nan)])[o]).ffill().fillna(PRICES[sym]).to_numpy()
        half_b, half_a = rng.integers(0, 2, len(t_all)), rng.integers(1, 3, len(t_all))
        bid = np.round(lev_all - tick * half_b, 2)
        ask = np.round(lev_all + tick * half_a, 2)
        n = len(t_all)
        rows.append(pd.DataFrame({
            "sym_root": sym, "ex": v, "bid": bid, "bidsiz": rng.integers(1, 20, n).astype(float),
            "ask": ask, "asksiz": rng.integers(1, 20, n).astype(float),
            "part_time_us": t_all.astype(float), "time_m_us": (t_all + rng.integers(20, 400, n)).astype(float),
            "qu_cond": np.where(rng.random(n) < 0.002, "N", "R"),
            "qu_cancel": np.where(rng.random(n) < 0.001, "B", ""),
            "secstat_ind": "", "sym_suffix": ""}))
    df = pd.concat(rows, ignore_index=True)
    df.loc[df.sample(frac=0.001, random_state=1).index, "part_time_us"] = np.nan
    bad = df.sample(frac=0.001, random_state=2).index
    df.loc[bad, "bid"] = df.loc[bad, "ask"] + 0.01                      # crossed within venue
    df = df.sort_values(["time_m_us"], kind="stable").reset_index(drop=True)
    df["qu_seqnum"] = np.arange(len(df), dtype=float)
    for c in ("sym_root", "ex", "qu_cond", "qu_cancel", "secstat_ind", "sym_suffix"):
        df[c] = df[c].astype("category")
    return df


def write_day(cache_dir: Path, d: date, seed: int):
    rng = np.random.default_rng(seed)
    span = (T_END - T_START) / 1e6
    mkt, sec = _jumps(rng, 0.8, span), _jumps(rng, 0.5, span)
    out = Path(cache_dir) / "raw"
    out.mkdir(parents=True, exist_ok=True)
    for sym in PRICES:
        symbol_quotes(rng, sym, mkt, sec).to_parquet(out / f"{sym}_{d:%Y%m%d}.parquet", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cache-dir", type=Path, required=True)
    p.add_argument("--dates", type=date.fromisoformat, nargs="+", required=True)
    a = p.parse_args()
    for k, d in enumerate(a.dates):
        write_day(a.cache_dir, d, 100 + k)
        print(f"wrote synthetic quotes for {d}")
