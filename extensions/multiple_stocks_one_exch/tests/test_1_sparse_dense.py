"""Test 1 (spec): sparse vs. dense estimator.

The spec's version uses 30 minutes of one real day at 1 ms with a 1 s maximum lag (about 1.8
million intervals): W'W, W'Y, G and Omega must agree with a dense design matrix to a relative
1e-8, and again with a sample that starts mid-day (edge correction).

Here the synthetic case always runs (12 quote series, three securities, same grid size and
lags). The real-data case runs when a cached day exists: set CROSS_STOCK_TEST_DATE=YYYY-MM-DD
after `cross_stock.py calibrate` (or `pull`) has cached that day's raw quotes.
"""
import os

import numpy as np
import pytest

from hrvar.crossprod import ModelSpec, Moments, har_blocks, range_moments, window_rows_moments, z_mean
from hrvar.longrun import system_beta
from hrvar.vecm import ols
from simtools import dense_moments, synthetic_quotes

REL = 1e-8


def rel_err(a, b):
    return float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300))


def region_rel_err(a, b, spec=None, dy=None):
    """Largest error in correlation units: |a_ij - b_ij| / sqrt(b_ii b_jj) (for W'Y, the
    diagonals of W'W and Y'Y). Unlike max-normalization, T in the corner of W'W can't hide
    x'x errors, and entries that are zero by construction (sum of demeaned z) don't blow up."""
    if dy is None:
        d = np.sqrt(np.abs(np.diag(b)))
        scale = np.outer(d, d)
    else:
        scale = np.outer(np.sqrt(np.abs(spec)), np.sqrt(np.abs(dy)))
    diff = np.abs(a - b)
    # a column with no variation must be exactly zero in both
    err = np.where(scale > 0, diff / np.where(scale > 0, scale, 1), np.where(diff > 0, np.inf, 0))
    return float(err.max())


def compare(sys, spec, t0, t1, keep=None, masks=(), check_ols=True):
    mu = z_mean(sys, spec, t0, t1)
    M = range_moments(sys, spec, mu, t0, t1)
    if masks:
        M = M - window_rows_moments(sys, spec, mu, masks)
    WW, WY, YY, T = dense_moments(sys, spec.beta, spec.blocks, mu, t0, t1, keep)
    assert M.T == T
    assert region_rel_err(M.WW, WW) < REL, region_rel_err(M.WW, WW)
    e = region_rel_err(M.WY, WY, np.diag(WW), np.diag(YY))
    assert e < REL, e
    assert rel_err(M.YY, YY) < REL
    if not check_ols:
        return M
    dense = Moments(WW, WY, YY, T, 0)
    a, b = ols(M, spec), ols(dense, spec)
    assert rel_err(a.G, b.G) < REL, rel_err(a.G, b.G)
    assert rel_err(a.Omega, b.Omega) < REL
    return M


@pytest.fixture(scope="module")
def synthetic():
    rng = np.random.default_rng(1)
    T = 1_800_000 + 4000                     # 30 min at 1 ms plus pre-sample
    sys = synthetic_quotes(3, T, rng, rate=0.004)
    spec = ModelSpec(system_beta(3), har_blocks(1000, 2))     # 1 s of lags at 1 ms
    return sys, spec


def test_sparse_matches_dense_full_window(synthetic):
    sys, spec = synthetic
    t0 = spec.J + 2
    compare(sys, spec, t0, t0 + 1_799_999)


def test_sparse_matches_dense_midday_start(synthetic):
    """A sample starting mid-way exercises the edge correction at both ends."""
    sys, spec = synthetic
    compare(sys, spec, 700_000, 1_300_000)


def test_short_window_edges_dominate(synthetic):
    """Windows shorter than or close to the maximum lag: the edge terms are most of x'x.
    Dropping them must fail this check."""
    import hrvar.crossprod as cp
    sys, spec = synthetic
    for t0, t1 in [(1_000_000, 1_002_500), (1_000_000, 1_000_400)]:
        compare(sys, spec, t0, t1, check_ols=False)      # too short for OLS
    mu = z_mean(sys, spec, 1_000_000, 1_000_400)
    orig = cp._edge_xx
    try:
        cp._edge_xx = lambda *a, **k: np.zeros((spec.n * spec.B,) * 2)
        broken = range_moments(sys, spec, mu, 1_000_000, 1_000_400)
    finally:
        cp._edge_xx = orig
    WW = dense_moments(sys, spec.beta, spec.blocks, mu, 1_000_000, 1_000_400)[0]
    assert region_rel_err(broken.WW, WW) > 1e-3


def test_masked_windows_and_blocks_add_up(synthetic):
    sys, spec = synthetic
    t0, t1 = 200_000, 800_000
    masks = [(300_000, 300_000 + 66_000), (500_000, 500_017)]
    keep = np.ones(t1 - t0 + 1, bool)
    for A, B in masks:
        keep[A - t0:B - t0 + 1] = False
    compare(sys, spec, t0, t1, keep=keep, masks=masks)
    # blocks of a range add up exactly to the whole range (same mu)
    mu = z_mean(sys, spec, t0, t1)
    whole = range_moments(sys, spec, mu, t0, t1)
    cuts = [t0, 350_000, 351_000, 600_000, t1 + 1]
    parts = [range_moments(sys, spec, mu, cuts[k], cuts[k + 1] - 1) for k in range(len(cuts) - 1)]
    total = parts[0]
    for p in parts[1:]:
        total = total + p
    assert rel_err(total.WW, whole.WW) < REL
    assert rel_err(total.WY, whole.WY) < REL


def test_finer_blocks(synthetic):
    sys, spec = synthetic
    fine = ModelSpec(spec.beta, har_blocks(1000, 8))
    compare(sys, fine, 900_000, 1_200_000)


@pytest.mark.skipif(not os.environ.get("CROSS_STOCK_TEST_DATE"), reason="no cached real day")
def test_real_day():
    from datetime import date
    from hrvar.config import load_config
    from hrvar.run_day import build_day_system
    cfg = load_config()
    d = date.fromisoformat(os.environ["CROSS_STOCK_TEST_DATE"])
    sys, info = build_day_system(cfg, d, resolution_us=1000, log=lambda *a: None)
    spec = ModelSpec(system_beta(3), har_blocks(1000, 2))
    t0 = info["t0"] + 2 * 3600 * 1000          # 11:45, 30 minutes
    compare(sys, spec, t0, t0 + 1_799_999)
    t0 = info["t0"] + 4 * 3600 * 1000          # 13:45
    compare(sys, spec, t0, t0 + 1_799_999)


def test_many_blocks_sparse_edge_path():
    """The 1 µs calibration model (one security, ~1000 individual lags) takes the sparse
    edge-correction path; it must agree with the dense design too."""
    import hrvar.crossprod as cp
    rng = np.random.default_rng(7)
    sys = synthetic_quotes(1, 200_000, rng, rate=0.01)
    spec = ModelSpec(system_beta(1), har_blocks(1000, 300))
    assert spec.n * spec.B > cp.SPARSE_EDGE_MIN_COLS
    compare(sys, spec, 100_000, 125_000)
