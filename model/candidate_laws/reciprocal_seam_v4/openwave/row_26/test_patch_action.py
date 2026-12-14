"""Coefficient tests on all six-qutrit inputs and a finite detector control."""

import json
import numpy as np

from . import action_probe as a, patch_action as p
from .test_holder_action import contract


def test_simultaneous_derivatives():
    t, basis = a.traced(6)
    index = {word: i for i, word in enumerate(basis)}
    mul = a.table(basis)
    left, right, odd = [], [], []
    eye = np.eye(1, 720, dtype=complex)[0]
    for k in range(5):
        word = list(range(6))
        word[k], word[k + 1] = word[k + 1], word[k]
        i = index[tuple(word)]
        left.append(mul[i])
        right.append(mul[:, i])
        odd.append((eye - eye[left[k]]) / 2)

    def pull(x, visits):
        for j in reversed(visits):
            sx, xs = x[..., left[j]], x[..., right[j]]
            x = (x + sx[..., right[j]] + 1j * (xs - sx)) / 2
        return x

    def scores(start):
        q = [2 * odd[0]]
        for j in range(1, 5):
            k = j - (j - start) % 2
            q.append(odd[k] + 2 * pull(odd[2 * j - 1 - k], [k]))
        return np.array(q + [2 * odd[-1]])

    first, second = [1, 3], [0, 2, 4]
    q, later = scores(1), pull(scores(0), first)
    np.testing.assert_array_equal(later, pull(q.conj(), first))
    d = np.array([0 * eye, odd[1], odd[1], odd[3], odd[3], 0 * eye])
    for j in range(6):
        np.testing.assert_array_equal(later[j], q[j ^ 1] + d[j] - d[j ^ 1])
    np.testing.assert_array_equal(q.sum(0), pull(q.sum(0), first + second))

    scalar = t[0].sum()
    sweep = t[0] / scalar
    # The trace is affine in each individual argument. Compute the exact
    # derivative of the normalized contraction by subtracting its scalar.
    deriv = {}
    for key in p.changes([0] * 6, 1):
        y = contract(index, {key: 1}) - t[0]
        deriv[key] = 1j * (y - y.sum() * sweep)
    for theta in (0, 0.5, 1):
        for cut in (False, True):
            assert set(p.changes([1] * 6, theta, cut).values()) == {1}
        for j, profile in enumerate(np.eye(6)):
            expected = scalar * (theta * q[j] + (1 - theta) * later[j])
            for k in first + second:
                expected = (expected + 1j * expected[left[k]]) / (1 + 1j)
            for cut in (False, True):
                shifts = p.changes(profile, theta, cut)
                actual = sum(value * deriv[key] for key, value in shifts.items())
                np.testing.assert_array_equal(actual, expected)

    for cut in (False, True):
        shifts = p.changes([-1, -1, 0, 0, 0, 0], 0.5, cut)
        expected = eye
        for j, z in p.open_turns(shifts):
            expected = (expected + 1j * z * expected[left[j]]) / (1 + 1j * z)
        actual = contract(index, shifts)
        np.testing.assert_array_equal(actual, expected * actual.sum())


def test_mixed_and_control():
    data = p.read()
    assert data == json.loads(p.OUT.read_bytes())
    assert data["regional_curl"]["middle"] == [126, 0, -126]
    assert data["regional_curl"]["inner"] == [0, 0, 0]
    assert data["original"]["twice_hits"] == [1, 1, 0, 0, 0, 0]
    assert data["cut"]["twice_hits"] == [0, 2, 0, 0, 0, 0]
    # A moving input need not obey the same reciprocity.
    assert np.max(abs(p.curl(0.5))) > 0
