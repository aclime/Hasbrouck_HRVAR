"""Test 4 (spec): latency calibration recovers a known delay.

NASDAQ and a venue v share an efficient price whose jumps originate at either venue. The other
venue learns of each jump a fixed 120 µs later plus a small random jitter (the noise), so
NASDAQ's quotes respond to v's no earlier than 120 µs. The calibration must return about
120 µs (within one 1 µs grid step). A venue that is a pure 120 µs delayed copy of NASDAQ
carries no news for NASDAQ to respond to, so the two-way design is the meaningful test.
"""
import numpy as np
import pandas as pd
import pytest

from hrvar.config import load_config
from hrvar.latency import calibrate_pair, choose_resolution, crosscheck

TICK = 1e-4
T0_US = 35_100_000_000          # 09:45


def venue_quotes(rng, jump_s, known_at, t_lo, t_hi, spread_rate, vary_spread=True):
    """Quotes of one venue: its view of the efficient price (jumps in the order it learns them)
    with a randomly varying spread, plus spread-only updates of its own."""
    o = np.argsort(known_at, kind="stable")
    t, lev = known_at[o], 5.0 + np.cumsum(jump_s[o])
    ns = rng.poisson(spread_rate)
    ts = rng.integers(t_lo, t_hi, ns)
    t_all = np.concatenate([t, ts])
    o = np.argsort(t_all, kind="stable")
    t_all = t_all[o]
    lev_all = np.concatenate([lev, np.full(ns, np.nan)])[o]
    lev_all = pd.Series(lev_all).ffill().fillna(5.0).to_numpy()
    half = TICK * (rng.integers(1, 3, len(t_all)) if vary_spread else np.ones(len(t_all)))
    last = np.append(t_all[1:] != t_all[:-1], True)
    return pd.DataFrame({"t_us": t_all[last], "bid": (lev_all - half)[last], "ask": (lev_all + half)[last]})


def simulate(rng, seconds=60, rate=300, delay=120, jitter=3, vary_spread=True):
    n = rng.poisson(rate * seconds)
    t_lo, t_hi = T0_US - 200_000, T0_US + seconds * 1_000_000
    jt = np.sort(rng.integers(t_lo, t_hi, n))
    js = rng.choice([-1, 1], n) * TICK
    at_nasdaq = rng.random(n) < 0.5
    lag = delay + rng.integers(0, jitter + 1, n)
    q_known = np.where(at_nasdaq, jt, jt + lag)
    v_known = np.where(at_nasdaq, jt + lag, jt)
    spread_rate = rate * seconds // 2 if vary_spread else 0
    return (venue_quotes(rng, js, q_known, t_lo, t_hi, spread_rate, vary_spread),
            venue_quotes(rng, js, v_known, t_lo, t_hi, spread_rate, vary_spread), seconds)


@pytest.fixture(scope="module")
def cfg():
    return load_config()


def test_recovers_120us(cfg):
    rng = np.random.default_rng(21)
    nq, vq, seconds = simulate(rng)
    res = choose_resolution(np.concatenate([nq["t_us"], vq["t_us"]]))
    assert res == 1
    out = calibrate_pair(cfg, nq, vq, res, T0_US, T0_US + seconds * 1_000_000)
    assert abs(out["delta_us"] - 120) <= 1, out


def test_event_crosscheck_lower_percentiles(cfg):
    """With constant spreads every new national best at v is news, and NASDAQ copies it after
    120-123 µs. NASDAQ can also get there sooner through its own next jump (the 1st percentile
    picks these up), which is why the spec uses the cross-check only as a sanity check that the
    onset sits near the lower percentiles."""
    rng = np.random.default_rng(22)
    nq, vq, _ = simulate(rng, vary_spread=False)
    xc = crosscheck({"Q": nq, "V": vq}, nq, "V", 10_000)
    assert xc["xc_reached"] > 100
    assert 119 <= xc["xc_p5_us"] <= 123
    assert xc["xc_p1_us"] <= xc["xc_p5_us"]


@pytest.mark.parametrize("seed,delay,jitter", [(24, 350, 5), (25, 60, 2)])
def test_other_delays_including_iex_like_bump(cfg, seed, delay, jitter):
    """A 350 µs delay (IEX's speed bump) must show up as such, not be pulled early."""
    rng = np.random.default_rng(seed)
    nq, vq, seconds = simulate(rng, delay=delay, jitter=jitter)
    out = calibrate_pair(cfg, nq, vq, 1, T0_US, T0_US + seconds * 1_000_000)
    assert abs(out["delta_us"] - delay) <= 1, out
