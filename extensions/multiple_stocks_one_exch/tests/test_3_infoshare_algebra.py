"""Test 3 (spec): information-share algebra."""
import numpy as np

from hrvar.infoshare import bounds, group_orderings, shares_all_orderings, system_groups


def random_pd(n, rng):
    A = rng.standard_normal((n, n))
    return A @ A.T + 0.1 * np.eye(n)


def test_shares_sum_to_one_every_ordering():
    rng = np.random.default_rng(3)
    for _ in range(5):
        om, psi = random_pd(12, rng), rng.standard_normal(12)
        _, groups = system_groups(["AAPL", "NVDA", "SPY"])
        sh, sigma2 = shares_all_orderings(psi, om, groups)
        assert sh.shape == (720, 6)
        assert np.abs(sh.sum(axis=1) - 1).max() < 1e-9
        assert np.isclose(sigma2, psi @ om @ psi)


def test_group_total_ignores_order_inside_group():
    rng = np.random.default_rng(4)
    om, psi = random_pd(12, rng), rng.standard_normal(12)
    _, groups = system_groups(["AAPL", "NVDA", "SPY"])
    flipped = [list(reversed(g)) for g in groups]           # ask before bid
    a, _ = shares_all_orderings(psi, om, groups)
    b, _ = shares_all_orderings(psi, om, flipped)
    assert np.abs(a - b).max() < 1e-12


def test_two_variable_closed_form():
    for rho in (0.0, 0.3, 0.8, -0.5):
        om = np.array([[1.0, rho], [rho, 1.0]])
        rows = bounds(np.array([[1.0, 1.0]]), om, [[0], [1]], ["x", "y"], ["m"])
        lo, hi = rows[0]["lower"], rows[0]["upper"]
        assert np.isclose(lo, (1 - abs(rho)) / 2) and np.isclose(hi, (1 + abs(rho)) / 2)


def test_singletons_match_replication_random_walk():
    """With one variable per group, group bounds equal the replication's per-price bounds."""
    from replication.random_walk import RandomWalkDecomp
    rng = np.random.default_rng(5)
    om, psi = random_pd(4, rng), rng.standard_normal(4)
    names = ["a", "b", "c", "d"]
    rw = RandomWalkDecomp(psi, om, names)
    rows = bounds(psi[None, :], om, [[0], [1], [2], [3]], names, ["m"])
    for r_ in rows:
        assert np.isclose(r_["lower"], rw.is_bounds.loc[r_["group"], "min"])
        assert np.isclose(r_["upper"], rw.is_bounds.loc[r_["group"], "max"])


def test_orderings_count():
    assert len(group_orderings([[0], [1], [2]])) == 6
    _, g = system_groups(["A", "B", "C"])
    o = group_orderings(g)
    assert o.shape == (720, 12) and all(sorted(r) == list(range(12)) for r in o)
