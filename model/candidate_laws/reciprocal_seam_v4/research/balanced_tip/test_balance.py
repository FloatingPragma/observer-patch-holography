"""Cross-check word lifts, observer records, the probe and changes of apparatus."""

from math import comb

import numpy as np
import pytest
from scipy.sparse import eye, kron
from scipy.sparse.linalg import expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..matched_supply import complement, local_work
from ..matched_supply.closed import Closed
from . import charge, driver, echo, plan, read
from .contact import Guide, Tip


@pytest.mark.parametrize("port,factor", [(1, 1), (2, 1), (3, 0), (4, -1)])
def test_both_ends_and_every_link(port, factor):
    for f in range(-9, 10):
        for b in (0, 1):
            meter = Tip(np.arange(2), b, f, port)
            assert sum(meter.delta) == (1-2*b)*(9+6*factor*f)
            for t, r in enumerate(meter.records):
                n = b ^ t
                expected = (3*n+f, f if port >= 2 else 0,
                            (f if port >= 3 else 0)-3*n, (f if port == 4 else 0)+3*(1-n))
                assert np.array_equal(r.fields[:4], (1-2*b)*np.array(expected))
                assert r.stocks[2]+r.stocks[4] == 5
    with pytest.raises(OverflowError):
        Tip(np.arange(2), 0, 10**12, port)


def test_full_generator_and_work():
    start, move = Guide(plan.FIRST), Guide(plan.SECOND)
    source = Closed(0, 0)
    assert len(source.book.words) == 924
    for c in (start, move):
        assert c.moves == source.moves == 3528
        assert abs(c.generator(0)-source.generator(0)).max() < 1e-12
        assert np.allclose(complement.rates(c), complement.rates(source), atol=1e-11, rtol=0)
    assert np.all(start.change(move) == 9)
    assert np.ptp(Guide(plan.FIRST, 1).change(Guide(plan.SECOND, 1))) > 0
    with pytest.raises(ValueError):
        start.generator(1)
    with pytest.raises(ValueError):
        Guide([1, 2])


@pytest.fixture(scope="module")
def observed():
    return read.replay()


def test_detector_and_controls(observed):
    accepted, *rejected = observed["readings"]
    assert accepted["port"] == 3 and {r["port"] for r in rejected} == {1, 2, 4}
    assert [r["common"] for r in accepted["switches"]] == [48, 9]
    for s in accepted["switches"]:
        assert not any(s["coefficients"]) and s["excess"][0] <= 0 <= s["excess"][1]
    for r in accepted["terminals"]:
        assert all(r["passed"].values())
        assert r["far"][0] > .99
        if r["side"]:
            assert r["supply"][1] < 0 < r["main"][0]
        else:
            assert r["main"][1] < 0 < r["supply"][0]
    for c in rejected:
        for r in c["terminals"]:
            assert not any(r["passed"].values())
        for s in c["switches"]:
            assert s["excess"][0]*s["excess"][1] > 0


def test_joint_generator_and_all_joint_outcomes():
    c = Guide((0,)*6)
    report = driver.route(4)
    h = driver.generator(c, report)
    d = np.array([[0, -RATE], [-RATE, 2/PHASE_DENOMINATOR]])
    expected = kron(eye(2), c.generator(0))+kron(d, eye(len(c.book.words)))
    assert abs(h-expected).max() < 1e-12
    arms, _ = local_work.prepare(c, (0, 0), spread=False)
    p = driver.rates(c, h, arms)
    r = np.hypot(RATE, 1/PHASE_DENOMINATOR)
    arrival = (RATE*np.sin(r*np.array(plan.PROBE_COUNTS))/r)**2
    for j, x in enumerate(arms):
        y = c.evolve(x, j, plan.PROBE_COUNTS)
        n = c.book.occupied[:, :2].sum(axis=1)
        stock = abs(y)**2 @ np.eye(3)[n]
        joint = np.c_[stock*(1-arrival[:, None]), stock*arrival[:, None]]
        assert np.max(abs(p[j]-joint)) < 1e-10
    clean, longer, marked = driver.sample()["rows"]
    assert not clean["missed"] and clean["far"][0] > .99
    assert longer["missed"] and longer["far"][1] < .66
    assert marked["missed"] and marked["far"][1] < .30


def test_mean_phase_without_terminal_bins(observed):
    w, m = np.array(plan.weights()), plan.ORDER
    x = np.linspace(-plan.LIMIT, plan.LIMIT, 101)
    estimate = (2*charge.fringes(x)-1) @ w
    remainder = plan.LIMIT**(2*m+1)/((2*m+1)*comb(2*m, m))
    assert np.max(abs(x-estimate)) <= remainder+1e-14
    for f in range(-6, 4):
        for home in (0, 1):
            assert abs(charge.phase(home, f)-(2*f-3)*plan.STEP/PHASE_DENOMINATOR) < 1e-14
    with pytest.raises(ValueError):
        charge.phase(0, 20)
    with pytest.raises(ValueError):
        charge.divide((1, 2), (-1, 1))
    result = charge.sample(observed)
    low, high = result["unit"]
    assert low < 2*plan.STEP/PHASE_DENOMINATOR < high
    for r, prediction in zip(result["rows"], observed["forecast"], strict=True):
        target = 3 if r["side"] else -3
        low, high = r["per_excess"]
        assert low < target < high and high-low < .06
        assert r["work_per_colour"][0]*3 < prediction["price"][0]
        assert r["work_per_colour"][1]*3 > prediction["price"][1]


def test_exposure_operators_and_interference(observed):
    c = Guide(plan.FIRST)
    whole = sum(echo.exposure(c, j, .5) for j in range(6))
    # Each mirrored contact's reference was shifted by 2g in the full guide.
    h = c.generator(0)+6*RATE*eye(len(c.book.words))
    assert abs(whole-h).max() < 1e-12
    inputs, _ = local_work.prepare(c, (0, 0), spread=False)
    signals = [c.evolve(x, j, [1])[0] for j, x in enumerate(inputs)]
    q = dict(contact=1, share=.5)
    p, _ = echo.fringes(c, signals, q)
    a = echo.exposure(c, 1, .5)
    for j, x in enumerate(signals):
        y = expm_multiply(-3j*a, x)
        assert abs(np.linalg.norm(x+1j*y)**2/4-p[j, 2]) < 1e-10
    rows = echo.sample()["rows"]
    for side in range(2):
        bare, shared, final = rows[3*side:3*side+3]
        assert all(r["passed"] for r in (bare, shared, final))
        assert bare["work"][1] < -.015 < shared["work"][0]
        assert shared["work"][0] < 0 < shared["work"][1]
        switches = observed["readings"][0]["terminals"][side]["work"]
        assert switches[0] < final["work"][1] and final["work"][0] < switches[1]
        assert max(r["peak"] for r in (bare, shared, final)) < plan.ECHO_LIMIT
