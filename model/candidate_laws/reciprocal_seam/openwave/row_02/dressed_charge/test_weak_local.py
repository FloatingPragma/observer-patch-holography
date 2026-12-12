"""Check the location flag, the return channel and both paired instruments."""

from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_local as w


def test_one_bit_leaves_two_slots_with_identical_writes():
    c = w.rest.t.c
    assert c.BEARINGS[1] == (1553752664, (2, 10, 0))
    assert {(27, 28), (28, 29)} <= set(c.EDGES)
    words = np.array([(7, 6, j, 34) for j in (26, 27, 29, 30)])
    field = c.shift(words, third=True)
    np.testing.assert_array_equal(field[1], field[2])
    q = (field[:, 1]+field[:, 2])//3
    np.testing.assert_array_equal(w.INSIDE, np.diag(q == 1))
    np.testing.assert_array_equal(w.OUTSIDE, np.diag(q != 1))
    assert np.unique(field, axis=0).shape[0] == 3


def test_recovery_on_the_counted_input_and_arbitrary_reference():
    p, delta = w.rest.support(w.records()["calibration"])
    assert 0 < delta < 2.22e-6
    with pytest.raises(ValueError, match="distinguishes"):
        w.correction(p, w.INSIDE)
    with pytest.raises(ValueError, match="Absent"):
        w.correction(w.INSIDE, w.OUTSIDE)
    basis = np.linalg.eigh(p)[1][:, 2:]
    for angle in (pi/6, pi/4):
        turn, _, k = w.rest.align(p, angle)
        y = turn@basis
        plane = y@y.conj().T
        a, b = y[::2], y[1::2]
        assert abs(abs(np.linalg.det(a))-k) < 1e-14
        np.testing.assert_allclose(a.conj().T@b, k*np.eye(2), atol=1e-14)
        channel = []
        for flag, slots in ((w.INSIDE, [1, 2]), (w.OUTSIDE, [0, 3])):
            rate, swap = w.correction(plane, flag)
            np.testing.assert_allclose(y[slots]@y[slots].conj().T, rate*np.eye(2), atol=1e-14)
            np.testing.assert_allclose(swap@flag@y, sqrt(rate)*y, atol=1e-14)
            channel.append((sqrt(rate), swap@flag))
        np.testing.assert_allclose(sum(r*u for r, u in channel), plane, atol=1e-14)
        np.testing.assert_allclose(sum(u.conj().T@u for _, u in channel), np.eye(4), atol=1e-14)
        # Tilt both input directions and let the reference include a spectator.
        perp = np.linalg.eigh(plane)[1][:, :2]
        tilted = sqrt(1-delta**2)*y+delta*perp
        x = tilted@np.array([[2, 1j, 1], [1, -3, 2j]])/sqrt(20)
        overlap = sum(abs(np.vdot(x, u@x))**2 for _, u in channel)
        assert 0 < 1-overlap <= 2*delta**2+1e-14
        assert abs(np.linalg.norm(w.INSIDE@x)**2-channel[0][0]**2) <= delta


def test_two_local_signs_and_the_hidden_carrier_alternatives():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    signs = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]])
    effects = [(np.eye(4)+i*np.kron(z, z))@(np.eye(4)+j*np.kron(x, x))/4 for i, j in signs]
    swap = np.eye(4)[[0, 2, 1, 3]]
    np.testing.assert_allclose(sum(effects[:3])-effects[3], swap)
    y = np.array([[2, 1j], [-3j, 1]])/sqrt(15)
    rho = np.outer(y.ravel(), y.ravel().conj())
    orbital, reference = y@y.conj().T, y.T@y.conj()
    marked = rho*np.kron(np.eye(2), np.ones((2, 2)))
    for mode, state in (("coherent", rho), ("marked", marked),
                        ("fixed", np.kron(np.diag([1., 0.]), reference)),
                        ("independent", np.kron(orbital, reference))):
        # Reorder two independent density tables (A R)(A R) into (A A)(R R).
        two = np.kron(state, state).reshape((2,)*8).transpose(0, 2, 1, 3, 4, 6, 5, 7)
        expected = [[np.trace(two.reshape(16, 16)@np.kron(a, b)) for b in effects]
                    for a in effects]
        actual = w.joint(y, mode)
        np.testing.assert_allclose(actual, expected, atol=1e-14)
        m = actual[3, :3].sum()+actual[:3, 3].sum()
        assert abs(1-2*m-np.trace(state@state)) < 1e-14
        assert abs(actual[:, 3].sum()-np.linalg.det(reference)) < 1e-14
        assert (m < 1e-14) == (mode == "coherent")
        assert (actual[:2, 3].sum() < 1e-14) == (mode in ("coherent", "marked"))


def test_changed_exchange_rate_at_the_paused_comparator():
    # Keep path, timing, slot alphabet and reference pointer fixed.
    i = np.eye(3)
    a, b = i[[1, 0, 2]], i[[0, 2, 1]]
    for gain in (1, 2):
        x, y = [expm(-1j*gain*pi*(i-s)/2) for s in (a, b)]
        route = x@y@x
        np.testing.assert_allclose(route[1], i[1], atol=1e-14)
        pair = np.kron(route[::2, ::2], route[::2, ::2])
        first = (np.eye(4)-np.diag([1, -1, -1, 1]))/2
        odd = (np.eye(4)-pair)@first/2
        expected = np.outer(w.BELL[3], w.BELL[3]) if gain == 1 else np.zeros((4, 4))
        np.testing.assert_allclose(odd, expected, atol=1e-14)


def test_counts_with_a_tomographic_replica_and_all_refusals():
    data = w.records()
    counts = np.asarray(data["calibration"])[:, 1:]
    frequencies = counts/counts.sum(axis=1, keepdims=True)
    rho = np.diag(frequencies[0]).astype(complex)
    contrasts = (frequencies[1:, 0]-frequencies[1:, 1]).reshape(-1, 2)
    for (i, j), (a, b) in zip(w.rest.PAIRS, contrasts, strict=True):
        rho[i, j] = (a+1j*b)/2
        rho[j, i] = rho[i, j].conjugate()
    values, basis = np.linalg.eigh(rho)
    x = basis[:, 2:]*np.sqrt(values[2:]/sum(values[2:]))
    result = w.report(x*sqrt(counts[0].sum()/data["trials"]), data)
    assert result["unstopped"]["reference"][1] < .157
    for name in ("sixth", "quarter"):
        row = result[name]
        for mode in ("coherent", "independent", "marked", "fixed", "restored"):
            reading = row[mode]
            assert sum(reading["arrivals"]) == result["pairs"]
            n = reading["arrivals"][3]
            if mode == "restored":
                assert np.sum(reading["flags"]) == n
                assert reading["mismatch"][1] < 2e-11
                continue
            assert sum(reading["sites"]) == n
            assert np.sum(reading["bell"]) == reading["sites"][3]
        for actual, predicted in (("reference", "predicted_reference"), ("at_a", "predicted_a")):
            lo, hi = row["coherent"][actual]
            left, right = row[predicted]
            assert max(lo, left) < min(hi, right)
        assert row["coherent"]["reference"][0] > .1728
        assert row["coherent"]["mismatch"][1] < 1.1e-10
        assert row["marked"]["equal_slot"][1] < 2.1e-10
        assert row["marked"]["mismatch"][0] > .239
        assert row["fixed"]["mismatch"][0] > .1728
        assert row["independent"]["mismatch"][0] > .286
