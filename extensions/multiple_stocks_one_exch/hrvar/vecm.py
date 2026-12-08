"""OLS from cross-product matrices, coefficient unpacking and innovation covariances.

G = (W'W)^-1 W'Y by a Cholesky solve (condition number logged);
Omega = (Y'Y - G'W'Y) / (T - m)                         (whole estimation range)
Omega_r = (Y_R'Y_R - G'W_R'Y_R - Y_R'W_R G + G'W_R'W_R G) / T_r   (regime r, day-level G)
"""
from dataclasses import dataclass

import numpy as np

from hrvar.crossprod import ModelSpec, Moments


@dataclass
class OLSResult:
    G: np.ndarray          # m x n
    Omega: np.ndarray      # n x n
    cond: float
    T: float
    n_events: int

    def unpack(self, spec: ModelSpec):
        """(c, alpha (n x r), Gammas (B x n x n)) with dp_t = c + alpha z~ + sum_b Gamma_b x_t,b."""
        c = self.G[0]
        alpha = self.G[spec.zcol].T
        gam = np.stack([self.G[spec.xcol(b)].T for b in range(spec.B)])
        return c, alpha, gam


def ols(M: Moments, spec: ModelSpec) -> OLSResult:
    from scipy.linalg import cho_factor, cho_solve
    from scipy.linalg.lapack import dpocon
    WW = (M.WW + M.WW.T) / 2
    cf = cho_factor(WW, lower=True)
    G = cho_solve(cf, M.WY)
    # 1-norm condition number estimate from the Cholesky factor (cheap for large W'W)
    rcond, info = dpocon(cf[0], np.abs(WW).sum(axis=0).max(), uplo="L")
    cond = float(1 / rcond) if info == 0 and rcond > 0 else np.inf
    Omega = (M.YY - G.T @ M.WY) / (M.T - spec.m)
    return OLSResult(G, (Omega + Omega.T) / 2, cond, M.T, M.n_events)


def regime_omega(M: Moments, G: np.ndarray) -> np.ndarray:
    om = (M.YY - G.T @ M.WY - M.WY.T @ G + G.T @ M.WW @ G) / M.T
    return (om + om.T) / 2


def impulse_response(alpha: np.ndarray, beta: np.ndarray, gammas: np.ndarray, spec: ModelSpec,
                     horizon: int, shocks: np.ndarray) -> np.ndarray:
    """Reduced-form (not orthogonalized) cumulative price responses by forward iteration.

    shocks: n x k, one unit-shock vector per column, applied at t = 0.
    Returns P with P[h, i, s] = price i at horizon h after shock s (h = 0 ... horizon).
    Only lags up to the horizon matter, so blocks beyond it are skipped."""
    n, k = shocks.shape
    P = np.zeros((horizon + 1, n, k))
    Pi = alpha @ beta.T
    use = spec.a <= horizon
    a, d, G = spec.a[use], spec.d[use], gammas[use]
    for t in range(horizon + 1):
        dp = shocks.copy() if t == 0 else Pi @ P[t - 1]
        if t >= 1:
            ia = t - a
            ok_a = ia >= 0
            if ok_a.any():
                idd = t - d[ok_a] - 1
                hi = P[ia[ok_a]]
                lo = np.where((idd >= 0)[:, None, None], P[np.maximum(idd, 0)], 0.0)
                dp = dp + np.einsum("bij,bjk->ik", G[ok_a], hi - lo)
        P[t] = (P[t - 1] if t else 0.0) + dp
    return P


def is_pd(Omega: np.ndarray) -> bool:
    try:
        np.linalg.cholesky(Omega)
        return bool(np.all(np.isfinite(Omega)))
    except np.linalg.LinAlgError:
        return False
