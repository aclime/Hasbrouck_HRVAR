"""Within-day confidence intervals from K intraday blocks (spec: Confidence intervals), and the
across-day Newey-West mean.

The whole model is re-estimated on K equal, non-overlapping blocks of the session (each using
the 10 s before its start for lags only). For each statistic theta (lower bound, upper bound,
midpoint):
    point estimate = full-day estimate
    SE             = sd(block estimates) / sqrt(K_used)
    CI             = theta +- t_{K_used - 1, (1 + level) / 2} * SE, clipped to [0, 1] (flagged)
A block-regime with fewer than min_events events or a non-PD Omega is dropped; with fewer than
min_blocks blocks left the SE is NA.
"""
from typing import List, Sequence, Tuple

import numpy as np


def block_bounds(t0: int, t1: int, K: int) -> List[Tuple[int, int]]:
    edges = np.linspace(t0, t1 + 1, K + 1).round().astype(np.int64)
    return [(int(edges[k]), int(edges[k + 1] - 1)) for k in range(K)]


def t_mult(level: float, df: int) -> float:
    from scipy.stats import t
    return float(t.ppf((1 + level) / 2, df))


def block_se(values: Sequence[float], min_blocks: int) -> Tuple[float, int]:
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], float)
    if len(v) < min_blocks:
        return np.nan, len(v)
    return float(v.std(ddof=1) / np.sqrt(len(v))), len(v)


def interval(theta: float, se: float, level: float, k_used: int):
    """(lo, hi, clipped)"""
    if not np.isfinite(se) or k_used < 2:
        return np.nan, np.nan, False
    m = t_mult(level, k_used - 1)
    lo, hi = theta - m * se, theta + m * se
    clipped = lo < 0 or hi > 1
    return max(lo, 0.0), min(hi, 1.0), clipped


def newey_west_mean(x: Sequence[float], lags: int) -> Tuple[float, float]:
    """Mean and its Newey-West (Bartlett) standard error."""
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    n = len(x)
    if n < 2:
        return (float(x.mean()) if n else np.nan), np.nan
    e = x - x.mean()
    s = e @ e / n
    for L in range(1, min(lags, n - 1) + 1):
        w = 1 - L / (lags + 1)
        s += 2 * w * (e[L:] @ e[:-L]) / n
    return float(x.mean()), float(np.sqrt(max(s, 0.0) / n))
