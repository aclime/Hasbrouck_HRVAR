"""Test 2 (spec): simulation with known truth.

Two securities, two quote sources each (4 prices, one efficient price per security), a known
short-lag VECM with cross-security lead-lag, and two simulated regimes with different Omega.
The production code (crossprod, vecm, longrun, infoshare, regimes) must recover psi, the
information-share bounds and the regime Omegas within sampling error. With a diagonal Omega
the true bounds collapse to a point and the estimated ones nearly do.
"""
import numpy as np
import pytest

from hrvar.crossprod import ModelSpec, har_blocks, range_moments, z_mean
from hrvar.infoshare import bounds
from hrvar.longrun import long_run
from hrvar.regimes import interval_moments
from hrvar.vecm import impulse_response, ols, regime_omega
from simtools import simulate_vecm

BETA = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]], float)      # Q0 - R0, Q1 - R1
BETA_PERP = np.array([[1, 0], [1, 0], [0, 1], [0, 1]], float)
BLOCKS = har_blocks(4, 2)                                          # {1}, {2}, {3,4}
ALPHA = np.array([[-0.30, 0.00], [0.20, 0.00], [0.00, -0.25], [0.00, 0.25]])
GAMMAS = np.zeros((3, 4, 4))
GAMMAS[0] = [[0.05, 0.02, 0, 0], [0.03, 0.04, 0, 0], [0.20, 0.05, 0.03, 0], [0.10, 0.10, 0, 0.02]]
GAMMAS[1] = [[0.02, 0, 0, 0], [0, 0.02, 0, 0], [0.05, 0, 0.01, 0], [0, 0.05, 0, 0.01]]
GAMMAS[2] = [[0.01, 0, 0, 0], [0, 0.01, 0, 0], [0.02, 0.01, 0, 0], [0.01, 0.02, 0, 0]]
GROUPS = [[0], [1], [2], [3]]
NAMES = ["S0-Q", "S0-R", "S1-Q", "S1-R"]


def corr_cov(sd, rho):
    c = np.full((4, 4), rho)
    np.fill_diagonal(c, 1)
    return np.outer(sd, sd) * c


def estimate(sys, regime_idx):
    spec = ModelSpec(BETA, BLOCKS)
    t0, t1 = spec.J + 2, sys.series[0].t[-1]
    mu = z_mean(sys, spec, t0, t1)
    M = range_moments(sys, spec, mu, t0, t1)
    fit = ols(M, spec)
    c, alpha, gam = fit.unpack(spec)
    lr = long_run(alpha, gam, spec, BETA_PERP, 2)
    regimes = {}
    for k, g in regime_idx.items():
        g = g[(g >= t0) & (g <= t1)]
        regimes[k] = regime_omega(interval_moments(sys, spec, mu, g), fit.G)
    return spec, fit, alpha, gam, lr, regimes


@pytest.fixture(scope="module")
def sim():
    rng = np.random.default_rng(11)
    T = 300_000
    regime = (rng.random(T // 50) < 0.3).repeat(50).astype(int)       # runs of 50 intervals
    om = [corr_cov(np.array([1.0, 1.2, 0.8, 1.0]) * 1e-4, 0.4),
          corr_cov(np.array([2.0, 2.2, 1.5, 1.8]) * 1e-4, 0.6)]
    sys = simulate_vecm(ALPHA, BETA, GAMMAS, BLOCKS, om, regime, rng, init=np.full(4, 4.0))
    idx = {k: np.where(regime == k)[0] + 1 for k in (0, 1)}            # series time t = index + 1
    return sys, om, regime, idx


def test_true_psi_closed_form_matches_irf():
    spec = ModelSpec(BETA, BLOCKS)
    lr = long_run(ALPHA, GAMMAS, spec, BETA_PERP, 2)
    P = impulse_response(ALPHA, BETA, GAMMAS, spec, 3000, np.eye(4))
    assert np.abs(P[-1] - lr.C).max() < 1e-8
    assert lr.checks()["C_rows_equal"]


def test_recovers_psi_bounds_and_regime_omegas(sim):
    sys, om, regime, idx = sim
    spec, fit, alpha, gam, lr, regimes = estimate(sys, idx)
    true = long_run(ALPHA, GAMMAS, spec, BETA_PERP, 2)
    assert lr.checks()["C_rows_equal"]
    assert np.abs(lr.psi - true.psi).max() < 0.03, (lr.psi, true.psi)
    for k in (0, 1):
        rel = np.abs(regimes[k] - om[k]).max() / np.abs(om[k]).max()
        assert rel < 0.03, (k, rel)
        est_b = bounds(lr.psi, regimes[k], GROUPS, NAMES, ["m0", "m1"])
        tru_b = bounds(true.psi, om[k], GROUPS, NAMES, ["m0", "m1"])
        for e, t in zip(est_b, tru_b):
            assert abs(e["lower"] - t["lower"]) < 0.03 and abs(e["upper"] - t["upper"]) < 0.03, (e, t)
    # the whole-sample Omega is the regime mixture
    mix = sum(om[k] * (regime == k).mean() for k in (0, 1))
    assert np.abs(fit.Omega - mix).max() / np.abs(mix).max() < 0.03


def test_diagonal_omega_bounds_collapse():
    rng = np.random.default_rng(12)
    T = 200_000
    om = np.diag([1.0, 1.5, 0.7, 1.2]) * 1e-8
    sys = simulate_vecm(ALPHA, BETA, GAMMAS, BLOCKS, [om], np.zeros(T, int), rng, init=np.full(4, 4.0))
    spec, fit, alpha, gam, lr, _ = estimate(sys, {})
    true = long_run(ALPHA, GAMMAS, spec, BETA_PERP, 2)
    for r in bounds(true.psi, om, GROUPS, NAMES, ["m0", "m1"]):
        assert abs(r["upper"] - r["lower"]) < 1e-12
    for r in bounds(lr.psi, fit.Omega, GROUPS, NAMES, ["m0", "m1"]):
        assert r["upper"] - r["lower"] < 0.02
