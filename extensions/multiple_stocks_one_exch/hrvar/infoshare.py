"""Cholesky-bounded group information shares (spec: Information shares and bounds).

For efficient price s, covariance Omega and a group ordering pi:
  order the variables by pi (bid before ask inside a group), P the permutation matrix;
  F = chol(P Omega P'); v = psi_s P' F; sigma2 = psi_s Omega psi_s';
  share of group g = sum of v_k^2 over g's variables / sigma2.
Bounds: min / max over all group orderings (6! = 720 for six groups). All orderings are
factorized at once (a batched Cholesky).

replication/random_walk.py does the same over all orderings of individual prices; with one
price per group the two agree (checked in tests).
"""
from itertools import permutations
from typing import Dict, List, Sequence

import numpy as np


def group_orderings(groups: Sequence[Sequence[int]]) -> np.ndarray:
    """(G!, n) variable orders: groups permuted, members kept in their order inside a group."""
    orders = []
    for perm in permutations(range(len(groups))):
        orders.append([v for g in perm for v in groups[g]])
    return np.array(orders, dtype=np.int64)


def shares_all_orderings(psi: np.ndarray, omega: np.ndarray, groups: Sequence[Sequence[int]]):
    """(orderings x groups) shares for one efficient price, plus sigma2."""
    orders = group_orderings(groups)
    po = omega[orders[:, :, None], orders[:, None, :]]          # P Omega P' for each ordering
    F = np.linalg.cholesky(po)
    v = np.einsum("ok,okj->oj", psi[orders], F)                 # psi P' F
    sigma2 = float(psi @ omega @ psi)
    v2 = v ** 2
    pos = np.argsort(orders, axis=1)                            # where each variable sits
    shares = np.zeros((len(orders), len(groups)))
    for g, members in enumerate(groups):
        shares[:, g] = np.take_along_axis(v2, pos[:, list(members)], axis=1).sum(axis=1)
    shares /= sigma2
    err = np.abs(shares.sum(axis=1) - 1).max()
    if err > 1e-9:
        raise ArithmeticError(f"group shares sum to 1 only within {err:.2e}")
    return shares, sigma2


def bounds(psi_rows: np.ndarray, omega: np.ndarray, groups: Sequence[Sequence[int]],
           group_names: Sequence[str], price_names: Sequence[str]) -> List[Dict]:
    """Rows {price, group, lower, upper, midpoint, sigma2_w} for every efficient price and group."""
    out = []
    for s, pname in enumerate(price_names):
        sh, sigma2 = shares_all_orderings(psi_rows[s], omega, groups)
        lo, hi = sh.min(axis=0), sh.max(axis=0)
        for g, gname in enumerate(group_names):
            out.append({"price": pname, "group": gname, "lower": float(lo[g]), "upper": float(hi[g]),
                        "midpoint": float((lo[g] + hi[g]) / 2), "sigma2_w": sigma2})
    return out


def system_groups(symbols: Sequence[str]):
    """Six groups in the fixed variable order: (names, index lists)."""
    names, idx = [], []
    for k, s in enumerate(symbols):
        names += [f"{s}-Q", f"{s}-R"]
        idx += [[4 * k, 4 * k + 1], [4 * k + 2, 4 * k + 3]]
    return names, idx
