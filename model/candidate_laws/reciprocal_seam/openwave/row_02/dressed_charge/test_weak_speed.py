"""All twelve axes and the signed current, independent of the moment certificate."""

from fractions import Fraction as F

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_speed as w


def test_certificate_and_counts():
    result = w.run()
    assert result["internal_bound"] > 4.79 and result["high_visibility_bound"] > 4.09
    m2, m3 = result["high_visibility_margins"]
    assert m2 > .009 and m3 > .002
    for panel in result["counters"]:
        assert panel["necessary_gap"] > 4.2
        m2, m3 = panel["pulse_margins"]
        assert m2 > .009 and m3 > .002
        for failures, plus, minus, other in panel["banks"]:
            assert failures > 0 and plus+minus+other == 2**38
        for sign, row in zip((-1, 1), panel["coefficients"], strict=True):
            expected = w.coefficients(sign, panel["visibility"])
            assert np.max(abs(row-expected)) < panel["error"]
    with pytest.raises(ValueError, match="Weight"):
        w.certify([1, 1, 1], [1, 1, 1], [1, 1, 1], 1)


def test_slow_axis_frequencies():
    # The exact frame Gram table is verified in test_orbital_algebra.fifth_turns.
    adj = w.f.cur.ob.marker.geometry()[0]
    unit = np.eye(12, dtype=int)
    opposite = (unit+adj+adj@adj == 0).astype(int)
    pole, side = unit-opposite, 2*adj+unit+opposite-1
    for i, j in w.f.cur.EDGES:
        # Square each difference x+y/sqrt(5), keeping (5x²+y²,xy) as integers.
        x, y = pole[i]-pole[j], side[i]-side[j]
        assert sorted(zip(5*x*x+y*y, x*y, strict=True)) == [(0, 0)]*4+[(4, 0)]*4+[(6, -1)]*4


def test_polynomial_and_extrema():
    # Bound d1 and d2 with the same signed square root in both numerator and denominator.
    z = F(44721359, 10**8)
    left = (1-z-F(1, 10**8), 2*z)
    right = (1-z, 2*z+F(2, 10**8))

    def ratio(a, b, power):
        return sum(x**power for x in a)/sum(x*x for x in b)

    assert F(4, 3)*ratio(right, left, 4) < F(".88446")
    assert F(4, 15)*ratio(left, right, 6) > F(".13037")
    assert F(8, 315)*ratio(right, left, 8) < F(".00961")
    end = F("1.15")**2
    assert -2*F(".88446")+6*F(".13037")*end < 0
    assert 2-2*F(".88446")*end+3*F(".13037")*end**2-4*F(".00961")*end**3 > 0
    # q=3, cosine through degree four and sine through degree nine.
    assert 3*max(right)*F("1.15") < F("3.1")
    assert F(9, 2)-F(81, 24)*ratio(right, left, 4)*end > F(3, 2)
    a, b, c, d = map(F, ("2.985", ".991", ".164", ".017"))
    assert F(3**3, 6)*ratio(left, right, 4) > a
    assert F(3**5, 120)*ratio(right, left, 6) < b
    assert F(3**7, 5040)*ratio(left, right, 8) > c
    assert F(3**9, 362880)*ratio(right, left, 10) < d
    # Concavity gives an upper tangent on [0,end].
    assert 6*b-24*c*end > 0
    assert -2*a+6*b*end-12*c*end**2+20*d*end**3 < 0
    t = F(".72")
    at_t = 3*t-a*t**2+b*t**3-c*t**4+d*t**5
    slope = 3-2*a*t+3*b*t**2-4*c*t**3+5*d*t**4
    assert slope > 0 and at_t+slope*(end-t) < F(".96")
    assert 3-a+b-c+d < F(".86")


def direct(state, electrical, r):
    # The probe picks the three L and U placements through the original chamber map.
    f = w.f
    low, perm = f.placements(len(state))
    up = f.cur.WORD[:, 1] if len(state) == 132 else np.array(f.weak.WORDS)[:, 0]
    frame = f.cur.ob.marker.frame_turns.identity.oriented_cell_frames()[0]
    v = np.array(frame.evalf(), float).T
    v /= np.linalg.norm(v, axis=1)[:, None]
    score = r*(low@v)+v[up]
    coordinates = score@v.T
    work, speed = {}, {}
    for q in (0, 2, -2, 3, -3):
        a = state[:, None]*np.exp(1j*q*coordinates)
        b = f.images(a, 0) if electrical else a[perm]
        work[q] = (1-(a.conj()*b).real.sum(axis=1)).sum()/24
        if q == 0:
            jumps = coordinates[perm]-coordinates
            curvature = (jumps**2*(a.conj()*b).real).sum()/24
        # Half the difference of the mean positions after the two quadrature gates.
        else:
            speed[q] = -(a.conj()*coordinates*b).imag.sum()/12
    result = [curvature]
    for q in (2, 3):
        result.extend(((work[q]+work[-q])/2-work[0], (speed[q]-speed[-q])/2))
    return np.array(result)


@pytest.mark.parametrize("electrical", [False, True])
@pytest.mark.parametrize("r", [0, .1])
def test_unfitted_velocity(electrical, r):
    f = w.f
    u = f.cur.ob.reference(10)[:, 0]/2
    held = f.states("held")[:, 2]
    base = direct(held, electrical, r)
    for sign, pair in zip((-1, 1), f.weak.select(f.weak.source(10, u))[2], strict=True):
        word = f.weak.chamber()[2]@pair
        axes = f.weak.signs(10, word)[1:].T
        state = axes@np.array([1., 1j, 2., -1j])
        state /= np.linalg.norm(state)
        measured = direct(state, electrical, r)-base
        row = w.coefficients(sign, float(f.overlap().mean()) if electrical else 1)
        prediction = [w.curvature(row, r), *w.pulse(row, r, 2), *w.pulse(row, r, 3)]
        np.testing.assert_allclose(measured, prediction, atol=1e-12, rtol=0)
        if sign == -1:
            c, w2, j2, w3, j3 = measured
            assert j2*j2 > w.threshold(c, w2) and j3*j3 < w.threshold(c, w3)


def test_changed_charge_visibility():
    # Changing the action normalization from 18 to 2.25 raises the overlap to its eighth power.
    eta = w.f.overlap()[0]**8
    lower, upper = [w.coefficients(s, eta) for s in (-1, 1)]
    a, b = w.curvature(lower, 0), w.curvature(upper, 0)
    assert a > b > 0
    assert 0 < w.pulse(lower, 0, 2)[1]**2*(1/b-1/a) < 3
