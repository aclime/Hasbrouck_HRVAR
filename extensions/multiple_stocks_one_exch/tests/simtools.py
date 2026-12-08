"""Test utilities: a dense (full-grid) reference estimator and two simulators.

dense_moments builds the design matrix row by row over every grid interval, with no shared
code from crossprod.py, so it is an independent check of the sparse estimator.
"""
import numpy as np

from hrvar.grid import EventSeries, System

TICK = 1e-4      # log-price tick used by the synthetic quote generator


# ------------------------------------------------------------------ dense reference
def dense_levels(sys: System, lo: int, hi: int) -> np.ndarray:
    """(hi - lo + 1, n) price levels on every grid point, by forward fill."""
    P = np.empty((hi - lo + 1, sys.n))
    for i, s in enumerate(sys.series):
        col = np.full(hi - lo + 1, np.nan)
        before = s.t < lo
        col[0] = s.level[before][-1] if before.any() else s.init
        inside = (s.t >= lo) & (s.t <= hi)
        col[s.t[inside] - lo] = s.level[inside]
        # forward fill
        idx = np.where(~np.isnan(col), np.arange(len(col)), 0)
        np.maximum.accumulate(idx, out=idx)
        P[:, i] = col[idx]
    return P


def dense_design(sys, beta, blocks, mu, t0, t1, keep=None):
    """(W, Y) over t in [t0, t1] (optionally only where keep[t - t0] is True)."""
    J = blocks[-1][1]
    lo = t0 - J - 2
    P = dense_levels(sys, lo, t1)
    t = np.arange(t0, t1 + 1)
    if keep is not None:
        t = t[keep]
    k = t - lo
    Y = P[k] - P[k - 1]
    cols = [np.ones((len(t), 1)), P[k - 1] @ beta - mu]
    for a, d in blocks:
        cols.append(P[k - a] - P[k - d - 1])
    return np.hstack(cols), Y


def dense_moments(sys, beta, blocks, mu, t0, t1, keep=None):
    W, Y = dense_design(sys, beta, blocks, mu, t0, t1, keep)
    return W.T @ W, W.T @ Y, Y.T @ Y, len(W)


# ------------------------------------------------------- sparse quote-like data
def synthetic_quotes(n_sec: int, T: int, rng, rate=0.01, lead_lag=0.3, max_delay=40, origin=0):
    """Event lists that look like quotes: per security an efficient price with tick jumps at
    Poisson times; each of (Qbid, Qask, Rbid, Rask) follows it after a random delay, with a
    random spread. Security k+1 partly follows security k (cross-security lead-lag)."""
    series = []
    jumps_prev = None
    for s in range(n_sec):
        nj = rng.poisson(rate * T)
        jt = np.sort(rng.integers(origin + 1, origin + T, nj))
        js = rng.choice([-1, 1], nj) * TICK
        if jumps_prev is not None:
            take = rng.random(len(jumps_prev[0])) < lead_lag
            jt = np.concatenate([jt, jumps_prev[0][take] + rng.integers(1, 30, take.sum())])
            js = np.concatenate([js, jumps_prev[1][take]])
            o = np.argsort(jt, kind="stable")
            jt, js = jt[o], js[o]
        jumps_prev = (jt, js)
        base = 4.0 + s
        for src in range(2):
            delay = rng.integers(0, max_delay, len(jt))
            for side, sign in (("bid", -1), ("ask", 1)):
                t = jt + delay + rng.integers(0, 3, len(jt))
                lev = base + np.cumsum(js) + sign * TICK * rng.integers(1, 3, len(jt))
                # add pure spread noise events
                nn = rng.poisson(rate * T / 2)
                tn = rng.integers(origin + 1, origin + T, nn)
                t_all = np.concatenate([t, tn])
                o = np.argsort(t_all, kind="stable")
                t_all = t_all[o]
                lev_all = np.concatenate([lev, np.full(nn, np.nan)])[o]
                # noise events re-quote the current efficient level with a new spread
                eff = base + np.concatenate(([0.0], np.cumsum(js)))[np.searchsorted(jt, t_all, side="right")]
                fill = np.isnan(lev_all)
                lev_all[fill] = eff[fill] + sign * TICK * rng.integers(1, 3, fill.sum())
                # keep the last value per time, strictly increasing, changes only
                last = np.append(t_all[1:] != t_all[:-1], True)
                t_all, lev_all = t_all[last], lev_all[last]
                init = base + sign * TICK
                prev = np.concatenate(([init], lev_all[:-1]))
                chg = lev_all != prev
                series.append(EventSeries(f"S{s}-{'QR'[src]}-{side}", t_all[chg], lev_all[chg], init))
    return System(series, 1)


# ------------------------------------------------------------ known-truth VECM
def simulate_vecm(alpha, beta, gammas, blocks, omegas, regime, rng, init=None):
    """Simulate dp_t = alpha beta' p_{t-1} + sum_b Gamma_b x_t,b + e_t on a grid of
    len(regime) intervals, with e_t ~ N(0, omegas[regime[t]]). Returns a System whose
    t = 0 ... T-1 (presample included in the returned path)."""
    T = len(regime)
    n = alpha.shape[0]
    chols = [np.linalg.cholesky(o) for o in omegas]
    e = np.empty((T, n))
    for k, L in enumerate(chols):
        idx = np.where(regime == k)[0]
        e[idx] = rng.standard_normal((len(idx), n)) @ L.T
    p = np.zeros((T + 1, n))
    if init is not None:
        p[0] = init
    Pi = alpha @ beta.T
    for t in range(1, T + 1):
        dp = Pi @ p[t - 1] + e[t - 1]
        for (a, d), G in zip(blocks, gammas):
            if t - a >= 0:
                dp += G @ (p[max(t - a, 0)] - p[max(t - d - 1, 0)])
        p[t] = p[t - 1] + dp
    series = [EventSeries(f"v{i}", np.arange(1, T + 1), p[1:, i], p[0, i]) for i in range(n)]
    return System(series, 1)
