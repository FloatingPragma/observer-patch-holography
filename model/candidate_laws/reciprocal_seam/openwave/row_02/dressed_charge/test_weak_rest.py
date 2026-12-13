"""Independently test the spin comparison, steering range and charge kicks."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigvalsh, expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_rest as w


def column():
    x = np.array([[3+1j, 1], [1j, 2], [1, -2j], [-3, 1+1j]])
    return x/np.linalg.norm(x)


def test_rest_for_every_input_under_a_nonorthogonal_change_of_basis():
    x = column()
    p = x@np.linalg.pinv(x)
    for phi in np.arange(19)*pi/19:
        v, angle, prediction = w.align(p, phi)
        np.testing.assert_allclose(v.conj().T@v, np.eye(4), atol=1e-14)
        # Rebuild the first turn by exponentiation and inspect the second.
        a = np.exp(1j*phi)
        h = np.kron(np.eye(2), [[0, a.conjugate()], [a, 0]])/2
        last = v@expm(1j*angle*h)
        np.testing.assert_allclose(last[::2], np.eye(4)[::2], atol=1e-14)
        y = v@x
        g = x.conj().T@x
        np.testing.assert_allclose(y[::2].conj().T@y[1::2], prediction*g, atol=1e-14)
        # Keep the second column oblique. Check current from Q and exchange.
        k = (np.eye(4)-w.t.PARITY)/2
        q = np.diag(w.Q)
        j = 1j*(k@q-q@k)
        response = -1j*(q@j-j@q)
        np.testing.assert_allclose(y.conj().T@j@y, 0, atol=1e-14)
        np.testing.assert_allclose(eigvalsh(y.conj().T@response@y, g), prediction,
                                   atol=1e-14, rtol=0)


def test_counted_plane_and_an_independent_search_for_both_extremes():
    x = column()
    rng = np.random.default_rng(44)
    records = w.calibrate(rng, x, .001)
    assert all(sum(row) == w.t.TRIALS for row in records)
    p, e = w.support(records)
    exact = x@np.linalg.pinv(x)
    assert np.linalg.norm(p-exact, 2) <= e
    bounds = w.envelope(records)
    assert bounds["resolved"]
    left, right = bounds["extreme_overlap"]
    assert left < abs(exact[0, 3]) < right
    # Compute the determinant on the two compressed input directions
    # for actual exchange turns, independent of the quadratic form decoder.
    g = x.conj().T@x
    masses = []
    for phi in np.arange(2048)*pi/2048:
        _, angle, _ = w.align(exact, phi)
        a = np.cos(angle/2)*x[::2]-1j*np.sin(angle/2)*np.exp(-1j*phi)*x[1::2]
        masses.append(sqrt((np.linalg.det(g)/np.linalg.det(a.conj().T@a)).real))
    for value, (lo, hi) in zip((min(masses), max(masses)), bounds["endpoints"], strict=True):
        assert lo < value < hi


def test_independent_kicks_and_current_bound():
    x = column()
    rng = np.random.default_rng(25)
    for y in (x, w.align(x@np.linalg.pinv(x), pi/6)[0]@x):
        v = w.current(rng, y, .001)
        g = y.conj().T@y
        currents = eigvalsh(y.conj().T@w.t.CURRENT@y/2, g)
        assert max(abs(currents)) <= v["maximum"]
        receipt = w.impulses(rng, y, .001)
        expected = np.vdot(y[::2], y[1::2]).real
        for label in ("work", "recoil"):
            lo, hi = receipt[label]
            assert lo < expected < hi
    assert v["maximum"] < 1e-5


def test_discarding_a_column_and_balancing_a_scalar_direction():
    rng = np.random.default_rng(4)
    bad = np.eye(4)[:, :2]
    with pytest.raises(ValueError, match="two-column"):
        w.support(w.calibrate(rng, bad[:, :1], .1))
    # A pure longitudinal packet duplicated on both links has scalar
    # compression. The trace condition cannot be asserted in that case.
    duplicate = np.eye(4)[:, ::2]/sqrt(2)
    assert not w.envelope(w.calibrate(rng, duplicate, .1))["resolved"]
    with pytest.raises(ValueError, match="Missing second"):
        w.align(bad@bad.T, pi/4)


def test_deposited_counts_without_release_or_calibration_amplitudes():
    data = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())
    assert data["trials"] == w.t.TRIALS
    p, _ = w.support(data["calibration"])
    summary = w.envelope(data["calibration"])
    assert summary["gap"] > .00386 and summary["extreme_overlap"][0] > .11571
    for (lo, hi), a, b in zip(summary["endpoints"], (2.04427, 2.09714),
                             (2.04431, 2.09718), strict=True):
        assert a < lo < hi < b

    def scores(row):
        assert sum(row["counts"]) == sum(row["position"]) == w.t.TRIALS
        for n, end in zip(row["counts"][1:], row["terminals"], strict=True):
            z = np.array(end["counts"])
            total = z.sum()
            assert n == total+end["rejected"]+end["failed"]
            signed = np.array([1, 1, 1, -1])@z@[1, -1, -1, 1]
            yield 4*signed/total, 4*w.t.error(total)

    intervals = []
    for key, phi in (("sixth", pi/6), ("quarter", pi/4)):
        run = data[key]
        assert w.current_limit(run["current"]) < 5e-7
        _, _, k = w.align(p, phi)
        pair = np.array([[w.t.decode(z) for z in row] for row in run["impulses"]])
        work = np.array([-.5, 1., -.5])@pair[:, 0, 0]
        velocity = (pair[2, 1, 0]-pair[0, 1, 0])/(2*sqrt(3))
        assert abs(work-k) < 3e-7 and abs(velocity-k) < 1e-7
        for gain, rate in (("unit", 1), ("half", .5)):
            g = run[gain]
            clock, radius = w.t.decode(g["clock"])
            assert abs(clock-np.cos(rate)) < radius
            a, d = w.t.slope(g["banks"])
            assert abs(k-a) < d
            if gain == "unit":
                intervals.append((1/(a+d), 1/(a-d)))
            for sign, bank in zip((-1, 1), g["banks"], strict=True):
                moved = w.t.displacement(bank, np.array([rate, 0]))
                lo, hi = moved["observed"]
                assert min(sign*lo, sign*hi) > 0
                assert lo < moved["predicted"][1] and hi > moved["predicted"][0]
                for row in bank:
                    assert all(s-e > 2.111 for s, e in scores(row))
        assert all(s+e < .519 for s, e in scores(run["marked"]))
    assert intervals[0][1] < intervals[1][0]
