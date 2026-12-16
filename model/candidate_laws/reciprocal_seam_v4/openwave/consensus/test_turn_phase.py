"""Compare physical readings to the registered Hamiltonian and withheld returns."""

import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import turn_phase as t


def native(n, k):
    labels = {i: 4 if i < k else 0 for i in range(n)}
    sec = Sector([(i, i + 1) for i in range(n - 1)], labels, [0] * (n - 1))
    p = {tuple(np.flatnonzero(w)): j for j, w in enumerate(sec.words)}
    take = [p[x] for x in t.placements(n, k)]
    return [expm(-1j * sec._generator([i]))[np.ix_(take, take)] for i in range(n - 1)]


def test_echo_all_sectors():
    c, h = t.block()
    for k in range(5):
        matrices = native(4, k)
        for word in (c, h, h * 2):
            v = np.eye(len(t.placements(4, k)))
            for e in word:
                v = matrices[e] @ v
            np.testing.assert_allclose(v, t.run(4, k, word), atol=2e-13, rtol=0)
    b = t.check_block()
    assert b["lower_error"] == 0
    assert abs(b["half_trace"] - t.ERROR) < 1e-14
    assert abs(b["error"] - t.ERROR) < 1e-14
    assert abs(b["commutator_trace"] + 1) < 1e-14


def test_two_letters_no_postselection():
    letters = np.kron(np.eye(2), np.array([[1], [-1]]) / np.sqrt(2))
    basis = np.zeros((28, 4))
    for n, (i, j) in enumerate(t.placements(8, 2)):
        if i < 4 <= j:
            basis[n] = np.kron(letters[i], letters[j - 4])
    output = t.run(8, 2, t.phase(2, 6), basis)
    ideal = basis @ np.diag([1, 1, 1, -1])
    assert abs(np.linalg.norm(output - ideal, 2) - t.ERROR) < 1e-14
    # One full permutation in place of each physical turn cannot entangle.
    classical = t.run(8, 2, [e for e in t.phase(2, 6) for _ in range(2)], basis)
    assert np.linalg.norm(classical - ideal, 2) > 1


def test_flag_before_launch():
    v, other = t.output()
    assert np.isclose(np.linalg.norm(v) ** 2 + other, 1 / 8, rtol=0, atol=1e-14)
    # Full conditional memory even before the pilot or terminal analyzer.
    r = np.array([1, -1, 0, 0]) / np.sqrt(2)
    a = np.roll(r, 2)
    expected = np.stack(
        [np.outer(r, r) + 1j * sign * np.outer(a, a) for sign in (1, 1, -1, -1)]
    )
    expected[[1, 3]] *= -1
    expected /= 8
    assert abs(np.linalg.norm(expected) ** 2 - 1 / 8) < 1e-14
    phase = np.vdot(expected, v)
    diff = np.linalg.norm(v - expected * phase / abs(phase)) ** 2 + other
    assert diff < (2 * t.ERROR) ** 2 / 8


def test_terminal_frequencies():
    record = json.loads(t.OUT.read_text())
    w = t.s.ordered(t.s.apparatus(4))
    for n, name in enumerate(("zero_delay", "one_sweep", "longer_delay")):
        row = t.trial(n)
        joint = np.array(row["joint"])
        assert abs(joint.sum() + row["other"] + row["failed_preparation"] - 1) < 2e-14
        assert joint.min() >= 0 and 0 < row["other"] < 1e-9
        assert max(abs(np.array(row["signed"]) + [w[n].imag, w[n].real])) < 8 * t.ERROR
        for k, x in row.items():
            np.testing.assert_allclose(x, record[name][k], atol=1e-14, rtol=0)
    np.testing.assert_allclose(t.trial(1, True)["signed"], 0, atol=1e-14, rtol=0)
    np.testing.assert_allclose(record["erased"]["signed"], 0, atol=1e-14, rtol=0)
