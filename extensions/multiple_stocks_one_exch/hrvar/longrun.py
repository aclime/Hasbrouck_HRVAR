"""Long-run impacts from the Granger representation (spec: Long-run impact matrix).

Gamma(1) = I - sum_b |L_b| Gamma_b
C        = beta_perp (alpha_perp' Gamma(1) beta_perp)^-1 alpha_perp'
alpha_perp: orthonormal basis of the null space of alpha' (replication.mvar.null_space, the
port of MATLAB's null). beta_perp: for prespecified within-security vectors, a 1 on each
security's rows in its column. psi_s is the mean of security s's rows of C (they should be equal).
"""
from dataclasses import dataclass
from typing import Dict, List

import numpy as np

from hrvar.crossprod import ModelSpec


def system_beta(n_sec: int, per_sec: int = 4) -> np.ndarray:
    """For each security with (Qbid, Qask, Rbid, Rask): Qbid-Qask, Rbid-Rask, Qbid-Rbid."""
    if per_sec != 4:
        raise ValueError("system_beta expects four quotes per security")
    beta = np.zeros((4 * n_sec, 3 * n_sec))
    for s in range(n_sec):
        o, c = 4 * s, 3 * s
        beta[o + 0, c + 0], beta[o + 1, c + 0] = 1, -1      # Qbid - Qask
        beta[o + 2, c + 1], beta[o + 3, c + 1] = 1, -1      # Rbid - Rask
        beta[o + 0, c + 2], beta[o + 2, c + 2] = 1, -1      # Qbid - Rbid
    return beta


def system_beta_perp(n_sec: int) -> np.ndarray:
    bp = np.zeros((4 * n_sec, n_sec))
    for s in range(n_sec):
        bp[4 * s:4 * s + 4, s] = 1.0
    return bp


@dataclass
class LongRun:
    Gamma1: np.ndarray
    C: np.ndarray
    psi: np.ndarray                 # n_sec x n: one row per efficient price
    alpha_sv: np.ndarray            # singular values of alpha
    row_rel_diff: List[float]       # max relative difference among each security's rows of C

    def checks(self, tol: float = 1e-6) -> Dict[str, object]:
        return {"alpha_singular_values": self.alpha_sv.tolist(),
                "alpha_rank_ok": bool(self.alpha_sv[-1] > 1e-10 * self.alpha_sv[0]),
                "C_rows_max_rel_diff": self.row_rel_diff,
                "C_rows_equal": bool(max(self.row_rel_diff) < tol)}


def long_run(alpha: np.ndarray, gammas: np.ndarray, spec: ModelSpec, beta_perp: np.ndarray,
             rows_per_sec: int) -> LongRun:
    from replication.mvar import null_space
    n = spec.n
    gamma1 = np.eye(n) - np.einsum("b,bij->ij", spec.widths.astype(float), gammas)
    a_perp = null_space(alpha.T)
    if a_perp.shape[1] != beta_perp.shape[1]:
        raise np.linalg.LinAlgError(f"alpha_perp has {a_perp.shape[1]} columns, expected {beta_perp.shape[1]}")
    C = beta_perp @ np.linalg.inv(a_perp.T @ gamma1 @ beta_perp) @ a_perp.T
    sv = np.linalg.svd(alpha, compute_uv=False)
    psi, rel = [], []
    for s in range(beta_perp.shape[1]):
        rows = C[s * rows_per_sec:(s + 1) * rows_per_sec]
        mean = rows.mean(axis=0)
        scale = np.abs(mean).max() or 1.0
        rel.append(float(np.abs(rows - mean).max() / scale))
        psi.append(mean)
    return LongRun(gamma1, C, np.array(psi), sv, rel)
