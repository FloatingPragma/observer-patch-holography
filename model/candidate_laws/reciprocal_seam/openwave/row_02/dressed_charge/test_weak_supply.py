"""Audit exact common support, independent timed histories and neutral reference copies."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_supply as t


def annihilate(generator, initial, factors):
    v = initial.astype(object)
    for c in t.polynomial(factors)[1:]:
        v = generator@v+c*initial.astype(object)
    assert not np.any(v)


def test_integral_annihilators_and_unique_shared_factor():
    h2 = t.f.w.chamber()[0]
    annihilate(h2, np.eye(66, dtype=int), t.TWO)
    # Distinct isolated roots and the first sixteen traces determine all
    # multiplicities by Vandermonde inversion. Compute traces by Newton sums.
    factors = [p for p, count in zip(t.TWO, (4, 1, 5, 5, 11, 5, 1, 4, 3, 5), strict=True)
               for _ in range(count)]
    poly = t.polynomial(factors)
    moments = [len(poly)-1]
    power = np.eye(66, dtype=object)
    for k in range(1, 16):
        power = h2@power
        moments.append(-k*poly[k]-sum(poly[j]*moments[k-j] for j in range(1, k)))
        assert moments[k] == power.trace()
    assert moments[0] == 66
    h, odd, quartet = t.s.chamber()
    assert np.array_equal(2*h, np.rint(2*h))
    assert np.array_equal(30*odd, np.rint(30*odd))
    assert np.array_equal(3*quartet, np.rint(3*quartet))
    # Ninety times the input, using integer coefficients throughout.
    v = (30*odd).astype(int)@t.s.z.three_sharp().astype(int)
    start = 3*v-(3*quartet).astype(int)@v
    assert start@start == 540
    annihilate((2*h).astype(int), start, t.THREE)
    # The entire common-price component, including any possible degeneracy.
    _, c, lift = t.f.w.chamber()
    word = lift.T@t.s.z.three_sharp().astype(int)
    remainder = 22*start-lift@c@word
    annihilate((2*h).astype(int), remainder, t.THREE[1:])
    assert word@c@word == 18
    assert word@(h2-10*np.eye(66, dtype=int))@c@word == 54
    assert t.certificate(False)[0] == ((0, 5), (4, 13))
    assert t.certificate(True)[0] == ()
    for prime in [1009, 10007]:
        assert t.common_degree(t.polynomial(t.THREE), t.polynomial(t.TWO), prime) == 2
        assert t.common_degree(t.polynomial(t.THREE), t.polynomial(t.TWO, 2), prime) == 0


def test_exact_supply_cost_and_dark_single_slot():
    h, odd, _ = t.f.w.chamber()
    # Projector on the sum of the two shared neutral lines.
    assert np.array_equal(odd@odd, 30*odd)
    assert np.array_equal((h@h-20*h+90*np.eye(66, dtype=int))@odd, np.zeros_like(odd))
    assert np.trace(odd) == 240
    assert np.trace(h@odd) == 2400
    for i in range(12):
        at_mouth = np.array([int(i in pos) for pos in t.f.w.PAIRS])
        assert not np.any(at_mouth@odd)
    assert np.count_nonzero(np.diag(odd)) > 0
    exact, raw, _ = t.table(times=None)
    assert abs(raw-1/(1152*660*66*15)) < 1e-22
    assert np.count_nonzero(exact) == 2
    for sign, value in zip((-1, 1), exact[exact > 0], strict=True):
        expected = 4*(1+sign*3/sqrt(10))/(220*1152*660*66**2)
        assert abs(value-expected) < 1e-24
    assert not t.table(half=True, times=None)[0].any()


def test_neutral_record_by_explicit_early_and_late_amplitudes():
    # Keep one orthogonal branch for every X word and untouched Y word.
    h = t.f.threshold.generator()
    _, four, quartet = t.s.chamber()
    a = four@t.s.z.three_sharp()
    a -= quartet@a
    h2 = t.f.w.chamber()[0]/2
    for half in [False, True]:
        times = 7
        out = np.zeros((660, 66, 66), complex)
        for j in range(times):
            # Charge waits late, supply waits early. The untouched hand's
            # fixed evolution commutes with its two measured moments.
            charged = expm_multiply(-.25j*(times-1-j)*h, a)
            neutral = expm(-.25j*j*h2/(2 if half else 1))
            out += charged[:, None, None]*neutral
        out *= sqrt(1/(1152*660))/(66*times)
        x, _, y, _ = t.spectra()
        expected = t.table(half, times)[0]
        np.testing.assert_allclose(np.vdot(out, out), expected.sum(), atol=1e-21, rtol=0.)
        # The Y moment is measured at its independent unit duty.
        np.testing.assert_allclose(np.vdot(out, out@h2), expected.sum(axis=0)@y,
                                   atol=1e-20, rtol=0.)
        flat = out.reshape(660, -1)
        np.testing.assert_allclose(np.vdot(flat, h@flat), expected.sum(axis=1)@x,
                                   atol=1e-20, rtol=0.)


def test_finite_leakage_and_held_joint_windows():
    for half in (True, False):
        joint, raw, gap = t.table(half)
        ideal = t.table(half, times=None)[0]
        assert np.all(joint >= ideal)
        assert (joint-ideal).sum() < raw*(4*pi/(gap*t.TIMES))**2
    data = t.run()
    for arm in ("receiver", "reference"):
        row = data[arm]
        assert row["successes"]+row["failures"] == t.STARTS
        for line, sign in zip(row["peaks"], (-1, 1), strict=True):
            lo, hi = line["price"]
            assert lo < 5+sign*sqrt(10)/2 < hi and line["floor"] > .02
    for key, row in data["joint"].items():
        table = np.array(row["counts"])
        assert table.sum()+row["failures"] == t.STARTS
        assert bool(table[0, 0]/table[0].sum() > .99) == (key == "together")
    controls = data["controls"]
    for row in controls.values():
        assert sum(row["counts"]) == t.STARTS
    assert controls["unit"]["counts"][1] > 6_000_000
    assert controls["short"]["counts"][1] > 300_000
    assert controls["half"]["counts"][1] < 10
    assert controls["marked"]["counts"][1] < 600
