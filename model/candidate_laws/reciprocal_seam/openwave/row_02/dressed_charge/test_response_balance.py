"""Independent finite operators, held comparisons and omitted-term controls."""

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import response_balance as meter


@pytest.fixture(scope="module")
def result():
    return meter.run()


def test_clock_precision_and_simultaneous_risk():
    weights = np.array(meter.WEIGHTS, float)
    x = np.linspace(-1.09, 1.09, 5001)
    got = np.sin(np.outer(x, np.arange(1, 7))/3)@weights
    np.testing.assert_allclose(got, x, rtol=0, atol=1e-8)
    means = 15+len(meter.METERS)*6*(5+2*meter.N-1)
    assert 2*means*np.exp(-meter.SHOTS*(float(meter.EPS)-1e-10)**2/2) < .01


def test_independent_swap_scores_and_direct_return():
    _, v = meter.pulse.flight(.5, 1.)
    z, a, b = meter.scores(v)
    rho = v@v.conj().T
    assert z == pytest.approx(sum(rho.diagonal()[::2].real))
    for k, measured in enumerate((a, b)):
        order = np.arange(meter.N)
        left = np.arange(k, meter.N-1, 2)
        order[left], order[left+1] = left+1, left
        assert measured == pytest.approx((1-np.trace(rho[order]).real)/2)
    squares = meter.pulse.arm.source.squares(False, True)
    h = meter.meter("ordinary", squares, None)
    signs = meter.clock(h, [v])
    np.testing.assert_allclose(signs[0], meter.pulse.quadratures(v)[1], atol=1e-12)
    seat = 32
    for k in (1, 3, 6):
        u = expm((-1j*k/3)*h)
        assert signs[0, k-1] == pytest.approx(np.trace(u@rho).imag)
        assert signs[seat+1, k-1] == pytest.approx(u[seat, seat].imag)
        pair = u[seat:seat+2, seat:seat+2].sum()/2
        assert signs[seat+1+meter.N, k-1] == pytest.approx(pair.imag)


@pytest.mark.parametrize("name,truth", [
    ("ordinary", (-1/24, 1/24, 1, 0)),
    ("reverse", (-1/24, -1/24, 1, 0)),
    ("offset", (-1/24+1/32, 1/24, 1, 0)),
    ("slow", (-1/24-1/32, 1/24, 31/32, 0)),
    ("even", (-1/24, 1/24, 1, 1/16)),
    ("odd", (-1/24, 1/24, 1, -1/16)),
])
def test_sign_centre_and_exchange_are_distinguishable(result, name, truth):
    p = result["panels"][name]
    assert p["consistent"] and abs(p["forecast"]-p["measured"]) <= p["allowance"] < .0001
    assert result["field"] == 1/24
    for key, x in zip(meter.LABELS, truth, strict=True):
        assert abs(p["estimates"][key]-x) < p["radii"][key] < .0022
    local = p["local"]
    c, m, j, d = truth
    bonds = j+d*(-1)**np.arange(meter.N-1)
    extra = c+1-j+1/24+(m-1/24)*(-1)**np.arange(meter.N)
    np.testing.assert_allclose(local["gains"], bonds, atol=local["gain_error"], rtol=0)
    np.testing.assert_allclose(local["extra"], extra, atol=local["extra_error"], rtol=0)


def test_one_fixed_defect_fails_and_a_combination_evades_five_moments(result):
    known = result["panels"]["local"]
    assert not known["consistent"]
    assert abs(known["forecast"]-known["measured"]) > 40*known["allowance"]
    hidden = result["panels"]["hidden"]
    assert hidden["consistent"]
    shift = np.pad(result["hidden"], (29, meter.N-35))
    assert max(abs(shift)) == pytest.approx(1/16)
    for r, contact in meter.pulse.CASES:
        _, v = meter.pulse.flight(r, contact)
        assert abs(np.vdot(v, shift[:, None]*v)) < 1e-12
    for p, expected in ((known, np.eye(meter.N)[32]/16), (hidden, shift)):
        local = p["local"]
        assert local["extra_error"] < .0001
        np.testing.assert_allclose(local["extra"], expected, atol=local["extra_error"], rtol=0)


def test_fifth_clock_never_enters_the_fit_and_missing_banks_fail(result):
    p = result["panels"]["ordinary"]
    data = np.array(p["counts"])
    data[-1, 3:] = meter.SHOTS//2
    changed = meter.fit(data)
    assert changed["forecast"] == p["forecast"] and changed["estimates"] == p["estimates"]
    assert not changed["consistent"]
    with pytest.raises(ValueError, match="Invalid"):
        meter.fit(data[:-1])
    with pytest.raises(ValueError, match="Invalid"):
        meter.local_check(np.zeros((66, 6)), np.zeros(66))
    data[1] = data[0]
    with pytest.raises(ValueError, match="Dependent"):
        meter.fit(data)
    data[1, 0] += 1
    with pytest.raises(ValueError, match="Unresolved"):
        meter.fit(data)
