"""Exact VECM cross-products from event lists (spec: Estimation method).

Model, for t in an estimation range U = [t0, t1] on the grid:
    y_t   = dp_t                                       (n)
    z~    = beta' p_{t-1} - mu                         (r)
    x_t,b = sum_{j in L_b} dp_{t-j} = p_{t-a_b} - p_{t-d_b-1}   (n per block, B blocks)
    w_t   = [1, z~, x_t,1, ..., x_t,B]                 (m = 1 + r + n B)
Needed: W'W, W'Y, Y'Y summed over t in U. Nothing is built over the full grid.

Lag moments. Let S_U(k) = sum_{u in U} d_u d_{u+k}' (n x n), summed over event pairs whose
FIRST event u lies in U (the partner may lie outside). Anchoring on u has two consequences:
  * y'x moments are exact with no correction: sum_t y_t x_t,b' = sum_{j in L_b} S_U(-j);
  * S over a partition of the day into blocks adds up exactly to the day's S.
For x'x, sum_{j in L_b} sum_{l in L_b'} S_U(j-l) counts each lag pair at times t with t-j in U
rather than t in U. The difference is exact and local to the two edges:
    + sum_{t in [t0, t0+J-1]}  xpre_t,b x_t,b'     (lags reaching before t0)
    - sum_{t in [t1+1, t1+J]}  xin_t,b  x_t,b'     (times after t1 whose lags reach into U)
with xpre/xin the block sums restricted to events before t0 / inside U. Both are piecewise
constant between event-driven breakpoints and are summed segment by segment.

Block sums of S use the exact trapezoid weights w(k) = #{j in L_b, l in L_b': j - l = k},
summed over each pair's lag range. This is the spec's C2 prefix-sum identity evaluated with a
local origin, which avoids differencing prefix sums that grow with the lag (~1e6).

Error-correction and intercept terms use the cumulative integral Zc of z~ and exact interval
counts (spec step 4). Moments over arbitrary windows (masks, burst regimes, the dense test
reference) come from rows_moments(), which evaluates w_t at given grid times.
"""
from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

import numpy as np

from hrvar.grid import System

try:
    import numba
    from numba import njit, prange
    HAVE_NUMBA = True
except ImportError:          # tests still run (slowly) without numba
    HAVE_NUMBA = False
    prange = range

    def njit(*args, **kwargs):
        if args and callable(args[0]):
            return args[0]
        return lambda f: f


# ---------------------------------------------------------------- model layout
def har_blocks(max_lag: int, n_individual: int = 2) -> List[Tuple[int, int]]:
    """Lag blocks L_b = (a_b, d_b). Lags 1..n_individual enter one at a time, then doubling:
    (N+1..2N), (2N+1..4N), ... capped at max_lag.
    n_individual=2 is the spec's doubling scheme ({1},{2},{3,4},{5..8},...);
    n_individual=8 is its finer sensitivity scheme."""
    blocks = [(j, j) for j in range(1, min(n_individual, max_lag) + 1)]
    a = len(blocks) + 1
    while a <= max_lag:
        d = min(2 * (a - 1), max_lag)      # each block doubles the lag reached so far
        blocks.append((a, d))
        a = d + 1
    return blocks


def blocks_from_config(scheme: str, max_lag: int) -> List[Tuple[int, int]]:
    if scheme == "doubling":
        return har_blocks(max_lag, 2)
    if scheme == "finer":
        return har_blocks(max_lag, 8)
    if scheme.startswith("individual:"):
        return har_blocks(max_lag, int(scheme.split(":")[1]))
    raise ValueError(f"unknown har_blocks scheme {scheme!r}")


@dataclass
class ModelSpec:
    beta: np.ndarray                     # n x r cointegrating vectors
    blocks: Sequence[Tuple[int, int]]

    def __post_init__(self):
        self.beta = np.asarray(self.beta, float)
        self.blocks = [tuple(map(int, b)) for b in self.blocks]
        self.a = np.array([b[0] for b in self.blocks], np.int64)
        self.d = np.array([b[1] for b in self.blocks], np.int64)
        if self.a[0] != 1 or np.any(self.a[1:] != self.d[:-1] + 1):
            raise ValueError("lag blocks must be contiguous from lag 1")

    @property
    def lag2blk(self) -> np.ndarray:
        """lag (0 ... J) -> block index (lag 0 maps to -1)."""
        if not hasattr(self, "_lag2blk"):
            out = np.full(self.J + 1, -1, np.int64)
            for b, (a, d) in enumerate(self.blocks):
                out[a:d + 1] = b
            self._lag2blk = out
        return self._lag2blk

    @property
    def n(self) -> int:
        return self.beta.shape[0]

    @property
    def r(self) -> int:
        return self.beta.shape[1]

    @property
    def B(self) -> int:
        return len(self.blocks)

    @property
    def J(self) -> int:
        return int(self.d[-1])

    @property
    def m(self) -> int:
        return 1 + self.r + self.n * self.B

    @property
    def widths(self) -> np.ndarray:
        return self.d - self.a + 1

    def xcol(self, b: int) -> slice:
        s = 1 + self.r + b * self.n
        return slice(s, s + self.n)

    @property
    def zcol(self) -> slice:
        return slice(1, 1 + self.r)

    @property
    def shifts(self) -> np.ndarray:
        """Grid shifts at which some column of w_t can change after an event."""
        return np.unique(np.concatenate(([0, 1], self.a, self.d + 1)))

    def names(self, series_names: Sequence[str]) -> List[str]:
        out = ["const"] + [f"z{k + 1}" for k in range(self.r)]
        for a, d in self.blocks:
            lab = f"L{a}" if a == d else f"L{a}-{d}"
            out += [f"{s}:{lab}" for s in series_names]
        return out


@dataclass
class Moments:
    """Cross-products over a set of grid intervals. Additive over disjoint sets."""
    WW: np.ndarray
    WY: np.ndarray
    YY: np.ndarray
    T: float
    n_events: int

    @classmethod
    def zeros(cls, spec: ModelSpec) -> "Moments":
        return cls(np.zeros((spec.m, spec.m)), np.zeros((spec.m, spec.n)), np.zeros((spec.n, spec.n)), 0.0, 0)

    def __add__(self, o):
        return Moments(self.WW + o.WW, self.WY + o.WY, self.YY + o.YY, self.T + o.T, self.n_events + o.n_events)

    def __sub__(self, o):
        return Moments(self.WW - o.WW, self.WY - o.WY, self.YY - o.YY, self.T - o.T, self.n_events - o.n_events)

    def to_npz(self, path):
        np.savez_compressed(path, WW=self.WW, WY=self.WY, YY=self.YY, T=self.T, n_events=self.n_events)

    @classmethod
    def from_npz(cls, path) -> "Moments":
        z = np.load(path)
        return cls(z["WW"], z["WY"], z["YY"], float(z["T"]), int(z["n_events"]))


# ------------------------------------------------------------ event-pair sums
@njit(parallel=True, cache=True)
def _pair_sums_numba(at, ai, ad, ua, ub, J, n, n_chunks):
    S = np.zeros((2 * J + 1, n, n))
    span = 2 * J + 1
    step = (span + n_chunks - 1) // n_chunks
    na = at.shape[0]
    for c in prange(n_chunks):
        klo = -J + c * step
        khi = min(klo + step - 1, J)
        if klo > khi:
            continue
        # first partner with t >= t_u + klo, moving forward as u advances
        p = 0
        lo_t = at[ua] + klo
        lo, hi = 0, na
        while lo < hi:
            mid = (lo + hi) // 2
            if at[mid] < lo_t:
                lo = mid + 1
            else:
                hi = mid
        p = lo
        for u in range(ua, ub):
            tu = at[u]
            while p < na and at[p] < tu + klo:
                p += 1
            q = p
            iu = ai[u]
            du = ad[u]
            while q < na and at[q] <= tu + khi:
                S[at[q] - tu + J, iu, ai[q]] += du * ad[q]
                q += 1
    return S


def _pair_sums_numpy(at, ai, ad, ua, ub, J, n):
    S = np.zeros((2 * J + 1, n, n))
    u = np.arange(ua, ub)
    lo = np.searchsorted(at, at[u] - J, side="left")
    hi = np.searchsorted(at, at[u] + J, side="right")
    for c0 in range(0, len(u), 20000):
        uu, l, h = u[c0:c0 + 20000], lo[c0:c0 + 20000], hi[c0:c0 + 20000]
        cnt = h - l
        rep_u = np.repeat(uu, cnt)
        offs = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        v = np.repeat(l, cnt) + offs
        np.add.at(S, (at[v] - at[rep_u] + J, ai[rep_u], ai[v]), ad[rep_u] * ad[v])
    return S


def pair_sums(sys: System, ua: int, ub: int, J: int) -> np.ndarray:
    """S[k + J] = sum over atoms u in [ua, ub) and partners v with t_v - t_u = k of d_u d_v'."""
    if ub <= ua:
        return np.zeros((2 * J + 1, sys.n, sys.n))
    if HAVE_NUMBA:
        n_chunks = max(1, numba.get_num_threads() * 4)
        return _pair_sums_numba(sys.atom_t, sys.atom_i, sys.atom_d, ua, ub, J, sys.n, n_chunks)
    return _pair_sums_numpy(sys.atom_t, sys.atom_i, sys.atom_d, ua, ub, J, sys.n)


def pair_count(sys: System, t0: int, t1: int, J: int) -> int:
    """Number of (ordered) event pairs the S loop visits for U = [t0, t1]."""
    at = sys.atom_t
    ua, ub = np.searchsorted(at, t0, "left"), np.searchsorted(at, t1, "right")
    t = at[ua:ub]
    return int((np.searchsorted(at, t + J, "right") - np.searchsorted(at, t - J, "left")).sum())


@njit(parallel=True, cache=True)
def _block_sums_numba(S2, a, d, J, pairs_b, pairs_c):
    """out[p] = sum_k w(k) S(k) for block pair (b, c) = pairs[p]."""
    npairs = pairs_b.shape[0]
    nn = S2.shape[1]
    out = np.zeros((npairs, nn))
    for p in prange(npairs):
        b = pairs_b[p]
        c = pairs_c[p]
        for k in range(a[b] - d[c], d[b] - a[c] + 1):
            w = min(d[b], d[c] + k) - max(a[b], a[c] + k) + 1
            if w > 0:
                row = k + J
                for e in range(nn):
                    out[p, e] += w * S2[row, e]
    return out


def _block_sums_numpy(S2, a, d, J, pairs_b, pairs_c):
    out = np.zeros((len(pairs_b), S2.shape[1]))
    for p, (b, c) in enumerate(zip(pairs_b, pairs_c)):
        k = np.arange(a[b] - d[c], d[b] - a[c] + 1)
        w = np.minimum(d[b], d[c] + k) - np.maximum(a[b], a[c] + k) + 1
        out[p] = (w.clip(0)[:, None] * S2[k + J]).sum(axis=0)
    return out



@njit(cache=True)
def _zx_kernel(at, ai, ad, k_lo, k_hi, a, d, t0, t1, starts, vals, cb, n):
    """sum_t z~_{t-1} x_t,b' and sum_t x_t,b for all blocks, one pass over the atoms.
    For atom u, block b covers z~(m) for m in [u + jlo - 1, u + jhi - 1]; a pointer into the
    Zc segment starts walks forward across blocks (m only increases)."""
    B = a.shape[0]
    r = vals.shape[1]
    ns = starts.shape[0]
    ZX = np.zeros((r, n * B))
    Xs = np.zeros(n * B)
    for k in range(k_lo, k_hi):
        u = at[k]
        i = ai[k]
        dv = ad[k]
        m0 = u - 1
        lo, hi = 0, ns
        while lo < hi:
            mid = (lo + hi) // 2
            if starts[mid] <= m0:
                lo = mid + 1
            else:
                hi = mid
        p = lo - 1
        for b in range(B):
            if a[b] > t1 - u:
                break
            jlo = max(a[b], t0 - u)
            jhi = min(d[b], t1 - u)
            if jlo > jhi:
                continue
            m1 = u + jlo - 2
            m2 = u + jhi - 1
            while p + 1 < ns and starts[p + 1] <= m1:
                p += 1
            col = b * n + i
            Xs[col] += (jhi - jlo + 1) * dv
            for c in range(r):
                z1 = 0.0
                if p >= 0:
                    z1 = cb[p, c] + (m1 - starts[p] + 1) * vals[p, c]
                ZX[c, col] -= z1 * dv
            while p + 1 < ns and starts[p + 1] <= m2:
                p += 1
            for c in range(r):
                z2 = 0.0
                if p >= 0:
                    z2 = cb[p, c] + (m2 - starts[p] + 1) * vals[p, c]
                ZX[c, col] += z2 * dv
    return ZX, Xs


@njit(cache=True)
def _sparse_x_fill(q, lo, hi, offs, at, ai, ad, lag2blk, n, rows, cols, vals):
    for r in range(q.shape[0]):
        pos = offs[r]
        for k in range(lo[r], hi[r]):
            rows[pos] = r
            cols[pos] = lag2blk[q[r] - at[k]] * n + ai[k]
            vals[pos] = ad[k]
            pos += 1


def _sparse_x(sys: System, spec: ModelSpec, q: np.ndarray, s_lo: int, s_hi: int):
    """Block regressors at grid times q as a sparse matrix, built from the atoms within J lags
    (restricted to atom times in [s_lo, s_hi], the xpre/xin versions). Cheap when the lag
    window holds few events, as in the 1 µs calibration model with ~1000 blocks."""
    from scipy.sparse import csr_matrix
    at = sys.atom_t
    lo = np.searchsorted(at, np.maximum(q - spec.J, s_lo), "left")
    hi = np.searchsorted(at, np.minimum(q - 1, s_hi), "right")
    hi = np.maximum(hi, lo)
    cnt = hi - lo
    offs = np.concatenate(([0], np.cumsum(cnt)[:-1])).astype(np.int64)
    nnz = int(cnt.sum())
    rows, cols, vals = np.empty(nnz, np.int64), np.empty(nnz, np.int64), np.empty(nnz)
    _sparse_x_fill(q, lo, hi, offs, at, sys.atom_i, sys.atom_d, spec.lag2blk, spec.n, rows, cols, vals)
    return csr_matrix((vals, (rows, cols)), shape=(len(q), spec.n * spec.B))


# --------------------------------------------------------- z~ and its integral
class ZCum:
    """z~(m) = beta' p(m) - mu and its running sum Zc(m) = sum_{origin <= m' <= m} z~(m')."""

    def __init__(self, sys: System, beta: np.ndarray, mu: np.ndarray, origin: int, end: int):
        at = sys.atom_t
        c = np.unique(at[(at > origin) & (at <= end)])
        self.starts = np.concatenate(([origin], c)).astype(np.int64)
        self.vals = sys.levels(self.starts) @ beta - mu
        lengths = np.diff(np.append(self.starts, end + 1)).astype(float)
        self.cb = np.vstack([np.zeros((1, beta.shape[1])),
                             np.cumsum(self.vals * lengths[:, None], axis=0)[:-1]])
        self.origin, self.end = origin, end

    def z(self, m: np.ndarray) -> np.ndarray:
        k = np.searchsorted(self.starts, m, side="right") - 1
        if np.any(k < 0):
            raise ValueError("z~ queried before its origin")
        return self.vals[k]

    def cum(self, m: np.ndarray) -> np.ndarray:
        """Zc(m); zero for m = origin - 1."""
        m = np.asarray(m, dtype=np.int64)
        k = np.searchsorted(self.starts, m, side="right") - 1
        out = np.zeros((len(m), self.vals.shape[1]))
        ok = k >= 0
        if np.any(m[~ok] < self.origin - 1) or np.any(m > self.end):
            raise ValueError("Zc queried outside its range")
        kk = k[ok]
        out[ok] = self.cb[kk] + (m[ok] - self.starts[kk] + 1)[:, None] * self.vals[kk]
        return out


def z_mean(sys: System, spec: ModelSpec, t0: int, t1: int) -> np.ndarray:
    """Mean of beta' p_{t-1} over t in [t0, t1] (the day mean that demeans z)."""
    zc = ZCum(sys, spec.beta, np.zeros(spec.r), t0 - 1, t1 - 1)
    return zc.cum(np.array([t1 - 1]))[0] / (t1 - t0 + 1)


# --------------------------------------------------------- rows (dense) moments
def _eval_x(sys: System, spec: ModelSpec, q: np.ndarray, clip: Optional[Tuple[int, int]] = None) -> np.ndarray:
    """(len(q), n B) block regressors x_b(q) = p(q - a_b) - p(q - d_b - 1); with clip=(lo, hi)
    the arguments are clipped into [lo, hi] (the xpre / xin edge versions)."""
    n, B = spec.n, spec.B
    X = np.empty((len(q), n * B))
    lo, hi = clip if clip else (np.iinfo(np.int64).min // 4, np.iinfo(np.int64).max // 4)
    for i, s in enumerate(sys.series):
        cache = {}

        def lev(shift):
            if shift not in cache:
                cache[shift] = s.at(np.clip(q - shift, lo, hi))
            return cache[shift]

        for b in range(B):
            X[:, b * n + i] = lev(int(spec.a[b])) - lev(int(spec.d[b]) + 1)
    return X


def rows_moments(sys: System, spec: ModelSpec, mu: np.ndarray, q: np.ndarray,
                 weights: Optional[np.ndarray] = None, chunk: int = 200_000) -> Moments:
    """Moments over grid times q, each counted `weights` times (default once). Exact when every
    column of w_t is constant on [q_k, q_k + weight_k - 1] (segments from breakpoints)."""
    q = np.asarray(q, dtype=np.int64)
    weights = np.ones(len(q)) if weights is None else np.asarray(weights, float)
    M = Moments.zeros(spec)
    for c0 in range(0, len(q), chunk):
        qq, ww = q[c0:c0 + chunk], weights[c0:c0 + chunk]
        W = np.empty((len(qq), spec.m))
        W[:, 0] = 1.0
        W[:, spec.zcol] = sys.levels(qq - 1) @ spec.beta - mu
        W[:, 1 + spec.r:] = _eval_x(sys, spec, qq)
        Y = sys.dp_at(qq)
        Wt = (W * ww[:, None]).T
        M.WW += Wt @ W
        M.WY += Wt @ Y
        M.YY += (Y * ww[:, None]).T @ Y
        M.T += float(ww.sum())
        M.n_events += int(np.count_nonzero(np.any(Y != 0, axis=1)))
    return M


def breakpoints(sys: System, spec: ModelSpec, A: int, Bnd: int) -> Tuple[np.ndarray, np.ndarray]:
    """Grid times in [A, Bnd] at which some column of w_t can change, and segment lengths."""
    if Bnd < A:
        return np.zeros(0, np.int64), np.zeros(0)
    at = sys.atom_t
    c = np.unique(at[(at >= A - spec.J - 1) & (at <= Bnd)])
    shifts = spec.shifts
    pts = [np.array([A], np.int64)]
    for c0 in range(0, len(c), 50_000):
        cand = (c[c0:c0 + 50_000, None] + shifts[None, :]).ravel()
        pts.append(cand[(cand > A) & (cand <= Bnd)])
    q = np.unique(np.concatenate(pts))
    w = np.diff(np.append(q, Bnd + 1)).astype(float)
    return q, w


def window_rows_moments(sys: System, spec: ModelSpec, mu: np.ndarray, windows: Sequence[Tuple[int, int]],
                        dense_max: int = 0) -> Moments:
    """Exact moments over a union of disjoint grid windows [A, B]. Short windows (<= dense_max
    intervals) are enumerated interval by interval; longer ones go segment by segment."""
    M = Moments.zeros(spec)
    short = [(A, B) for A, B in windows if B >= A and B - A + 1 <= dense_max]
    long_ = [(A, B) for A, B in windows if B - A + 1 > dense_max]
    if short:
        q = np.concatenate([np.arange(A, B + 1, dtype=np.int64) for A, B in short])
        M = M + rows_moments(sys, spec, mu, q)
    for A, B in long_:
        q, w = breakpoints(sys, spec, A, B)
        M = M + rows_moments(sys, spec, mu, q, w)
    return M


SPARSE_EDGE_MIN_COLS = 1000     # use sparse edge rows above this many block regressors


def _edge_xx(sys: System, spec: ModelSpec, A: int, Bnd: int, clip: Tuple[int, int]) -> np.ndarray:
    """sum_{t in [A, Bnd]} xclip_t x_t' over all blocks, (nB x nB). clip bounds the price-level
    arguments; equivalently the contributing atom times lie in [clip[0] + 1, clip[1]]."""
    q, w = breakpoints(sys, spec, A, Bnd)
    out = np.zeros((spec.n * spec.B, spec.n * spec.B))
    if spec.n * spec.B > SPARSE_EDGE_MIN_COLS:
        from scipy.sparse import diags
        big = np.iinfo(np.int64).max // 4
        for c0 in range(0, len(q), 20_000):
            qq, ww = q[c0:c0 + 20_000], w[c0:c0 + 20_000]
            Xc = _sparse_x(sys, spec, qq, clip[0] + 1, clip[1])
            X = _sparse_x(sys, spec, qq, -big, big)
            out += (Xc.T @ diags(ww) @ X).toarray()
        return out
    for c0 in range(0, len(q), 100_000):
        qq, ww = q[c0:c0 + 100_000], w[c0:c0 + 100_000]
        Xc = _eval_x(sys, spec, qq, clip)
        X = _eval_x(sys, spec, qq)
        out += (Xc * ww[:, None]).T @ X
    return out


# ------------------------------------------------------------ the main routine
def range_moments(sys: System, spec: ModelSpec, mu: np.ndarray, t0: int, t1: int,
                  log=None, return_S: bool = False):
    """Exact moments over the contiguous range U = [t0, t1] from event lists."""
    n, r, B, J = spec.n, spec.r, spec.B, spec.J
    at, ai, ad = sys.atom_t, sys.atom_i, sys.atom_d
    ua, ub = int(np.searchsorted(at, t0, "left")), int(np.searchsorted(at, t1, "right"))
    T = t1 - t0 + 1

    # lag cross-moments over pairs anchored in U
    S = pair_sums(sys, ua, ub, J)
    S2 = S.reshape(2 * J + 1, n * n)

    # x'x from block weights, upper triangle of block pairs
    pb, pc = np.triu_indices(B)
    fn = _block_sums_numba if HAVE_NUMBA else _block_sums_numpy
    bs = fn(S2, spec.a, spec.d, J, pb.astype(np.int64), pc.astype(np.int64))
    XX4 = np.zeros((B, B, n, n))
    XX4[pb, pc] = bs.reshape(-1, n, n)
    # exact edge corrections (local windows of length J)
    lower = _edge_xx(sys, spec, t0, min(t1, t0 + J - 1), (np.iinfo(np.int64).min // 4, t0 - 1))
    upper = _edge_xx(sys, spec, t1 + 1, t1 + J, (t0 - 1, t1))
    corr4 = (lower - upper).reshape(B, n, B, n).transpose(0, 2, 1, 3)
    XX4[pb, pc] += corr4[pb, pc]
    XX4[pc, pb] = XX4[pb, pc].transpose(0, 2, 1)
    XX = XX4.transpose(0, 2, 1, 3).reshape(n * B, n * B)

    # y'x and y'y
    YY = S[J].copy()
    XY = np.zeros((n * B, n))
    for b in range(B):
        yx = S[J - spec.d[b]: J - spec.a[b] + 1].sum(axis=0)       # sum_{j in L_b} S(-j)
        XY[b * n:(b + 1) * n] = yx.T

    # error-correction and intercept terms
    zc = ZCum(sys, spec.beta, mu, t0 - J - 2, t1 + J)
    seg_start = np.unique(np.concatenate(([t0 - 1], at[(at > t0 - 1) & (at <= t1 - 1)])))
    seg_len = np.diff(np.append(seg_start, t1)).astype(float)
    Zs = zc.z(seg_start)
    ZZ = (Zs * seg_len[:, None]).T @ Zs
    Zsum = zc.cum(np.array([t1 - 1]))[0] - zc.cum(np.array([t0 - 2]))[0]

    tu, iu, du = at[ua:ub], ai[ua:ub], ad[ua:ub]
    Zat = zc.z(tu - 1)
    ZY = np.zeros((r, n))
    Ysum = np.zeros(n)
    for i in range(n):
        k = iu == i
        ZY[:, i] = Zat[k].T @ du[k]
        Ysum[i] = du[k].sum()

    # sum_t z~_{t-1} x_t,b' and sum_t x_t,b, from events u in [t0 - J, t1 - 1]
    k_lo, k_hi = np.searchsorted(at, t0 - J, "left"), np.searchsorted(at, t1 - 1, "right")
    ZX, Xsum = _zx_kernel(at, ai, ad, k_lo, k_hi, spec.a, spec.d, t0, t1, zc.starts, zc.vals, zc.cb, n)

    WW = np.zeros((spec.m, spec.m))
    WW[0, 0] = T
    WW[0, spec.zcol] = WW[spec.zcol, 0] = Zsum
    WW[0, 1 + r:] = WW[1 + r:, 0] = Xsum
    WW[spec.zcol, spec.zcol] = ZZ
    WW[spec.zcol, 1 + r:] = ZX
    WW[1 + r:, spec.zcol] = ZX.T
    WW[1 + r:, 1 + r:] = XX
    WY = np.zeros((spec.m, n))
    WY[0] = Ysum
    WY[spec.zcol] = ZY
    WY[1 + r:] = XY
    n_events = int(len(np.unique(tu)))
    M = Moments(WW, WY, YY, float(T), n_events)
    return (M, S) if return_S else M
