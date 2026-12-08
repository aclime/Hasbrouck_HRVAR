"""
Cross-stock information shares at 10 µs (AAPL, NVDA, SPY on NASDAQ).

An extension of Hasbrouck, "Price Discovery in High Resolution", to a 12-variable VECM with
HAR lag blocks, burst regimes and Cholesky-bounded group information shares. See the README
in the parent folder and the spec PDF next to it.

Modules (in pipeline order):
    config      config.yaml loading, paths
    calendar    day selection, events.csv actions, masks, flags
    io_taq      pull and cache raw quotes per symbol-day (parquet)
    clean       filters, half-day and halt checks, log prices
    venues      per-venue step series
    latency     calibration VECMs, onset, pooling, event cross-check
    rom         Carteret-shifted ROM and burst-ETF NBBO
    grid        10 µs event lists, change times
    crossprod   S(k) event pairs (numba), block sums, edge correction, EC terms
    vecm        OLS, unpacking, Omega
    regimes     burst detection, regime cross-products, Omega_r
    longrun     Gamma(1), alpha_perp, C, psi
    infoshare   720 orderings, bounds
    ci          intraday blocks, SE, t intervals
    plots       figures
    run_day     one day's estimation (CLI: python -m hrvar.run_day --date YYYY-MM-DD)
    aggregate   combine days, summary, figures, REPORT.md
    batch       WRDS Cloud jobs (one job per day), built on replication/wrds_batch.py

Shared code from replication/ (taq_queries, helpers, mvar.null_space, wrds_batch) is imported,
never modified.
"""
import sys
from pathlib import Path

EXT_DIR = Path(__file__).resolve().parent.parent          # extensions/multiple_stocks_one_exch
PROJECT_ROOT = EXT_DIR.parent.parent                       # repo root

for _p in (str(PROJECT_ROOT), str(EXT_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
