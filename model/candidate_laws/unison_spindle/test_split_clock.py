"""Cross-check Spindle's three rotations and the conditional sign test."""
from itertools import product

import numpy as np
import pytest

from . import charged_flight as cf, clock, split_clock as sc, split_rank, split_score as ss


@pytest.mark.parametrize("key", list(cf.bookings())[4:])
def test_rank(key):
    groups = split_rank.certify(key)
    assert set(groups) == {"-1", "0", "1"}
    for record in groups.values():
        addresses = set(zip(record["writes"], record["addresses"], strict=True))
        assert len(addresses) == 42 and max(record["writes"]) <= 6
        assert record["error"] < 1.e-10


@pytest.mark.parametrize("key", list(cf.bookings())[4:])
def test_operator_order(key):
    info, tape, signs = cf.delivery(key)
    rows, u, v = sc.factors(info, tape, signs)
    terms = sc.spectrum(rows, u, v)
    # Independent age and sign reader follows the full history, including
    # every exposure that stays put, moves twice or loses its charge.
    d = clock.design(info, tape["lo"][:cf.STOP]-tape["hi"][:cf.STOP], signs[:cf.STOP])
    lookup = {(a["write"], a["receiver"]):i for i,a in enumerate(d)}
    select = np.array([lookup[t,h] for t,h in zip(rows["write"], rows["end"], strict=True)])
    assert len(set(select)) == len(rows) and (d["age"][select] == 1).all()
    ref = abs(clock.amplitude(d[select], cf.LOW, cf.RHO*cf.LOW))**2
    np.testing.assert_allclose(sc.probability(terms, [cf.LOW,0.,0.]), ref, atol=1.e-11, rtol=0.)
    # Compare with direct five-component multiplication at unrelated angles.
    ix, matrix = sc.harmonics(terms)
    assert matrix.shape == (len(rows), 42)
    assert {(1,0,0,0), (0,1,0,0), (0,0,1,0), (1,1,1,0), (0,0,0,1)} <= set(map(tuple,ix))
    for angles in [np.array([.6,.3,.2]), np.array([7.1,2.4,.4])]:
        def advance(x):
            z = np.eye(5, dtype=complex)
            z[:3,:3] += (np.exp(-1j*x)-1)*(np.eye(3)-clock.AXIS)
            z[3:,3:] *= np.exp(-1j*cf.RHO*x)
            return z
        a,b,c = angles
        state = advance(c) @ v @ advance(b) @ u @ advance(a) @ sc.reader.RESET
        plus = abs(state[:, 0]+np.where(rows["end"]%2, -1j, 1.)*state[:, 3])**2/2
        np.testing.assert_allclose(sc.probability(terms, angles), plus, atol=1.e-13)
        phases = ix@np.r_[angles, cf.RHO*sum(angles)]
        expansion = (abs(terms)**2).sum(1)+matrix@np.r_[np.cos(phases), np.sin(phases)]
        np.testing.assert_allclose(expansion, plus, atol=1.e-13)


def test_support_and_cusps():
    rng = np.random.default_rng(152)
    z = np.exp(2j*np.pi*np.arange(361)/361)
    Z, W = z[:, None], z[None, :]
    for g in [np.zeros(8), np.array([1.,0.,0.,0.,1.,-1.,0.,0.]),
              *list(rng.normal(size=(8,8))+1j*rng.normal(size=(8,8)))]:
        cap, sample = ss.support(g)
        grid = ((g[0]*Z+g[1]*W+g[2]*Z*W+g[3]*W/Z).real
                + abs(g[4]+g[5]/Z+g[6]/W+g[7]/(Z*W)))
        assert grid.max() <= cap and (g@sample).real <= cap
        assert cap-grid.max() < .003


def test_angle_budget():
    rows, terms = sc.panel("L2-8093")
    terms = terms[rows["opening"] == -1]
    p, q, cap, weight = ss.price(terms)
    gain = (p-q)/(q*(1-q))
    # Opposite phases can wrap many times. Check the expectation bound
    # for direct probability vectors and their mixtures without a fit.
    for a,b,c in product([0., .013, 1., 2*np.pi, 4*np.pi+1.e-6], repeat=3):
        true = sc.probability(terms, [a,b,c])
        bound = cap+weight*abs(1-np.exp(1j*a))
        mean = true*p/q+(1-true)*(1-p)/(1-q)
        assert np.log(mean).sum() <= (true-q)@gain+1.e-10 <= bound
    assert weight > 0 and np.linalg.norm(p-q) > 0.1


def test_measured_charges():
    report = ss.report()
    assert [report["totals"][s]["count"] for s in ("vacancy", "double", "single")] == [727,728,1128]
    combined = report["totals"]["charged"]
    assert 4.85 < combined["score"] < 5.2
    assert .07 < combined["lower95"] < .1 and combined["lower99"] > 0.
    assert report["totals"]["all"]["score"] < np.log(20)
    assert report["totals"]["single"]["score"] < 0.
    assert report["omit"]["L2-6093"]["score"] < np.log(20)
