"""Unmarked controls and independent tests of the endpoint inversion."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np
import pytest

from . import contact_ruler as r


def contrast(a):
    return np.diff(np.asarray(a), axis=0)[0] * 1.5 / r.UNIT


def test_full_replay():
    receipt = json.loads(r.OUT.read_bytes())
    assert r.read() == receipt
    native = receipt["trials"]
    for pair in native.values():
        for trials in pair:
            assert (
                np.max(
                    abs(contrast(trials["origin"]) - [0.5, 0.375, 0.3125, 0.2734375])
                )
                < 1e-9
            )
            assert np.max(abs(contrast(trials["far"]) - [0, 0, 0, 1 / 16])) < 1e-9
            assert abs(contrast(trials["middle"]) - 0.25) < 1e-9
    yes = native["reference"][0]
    changed = native["one_percent"][0]
    assert abs(contrast(yes["unmarked_middle"]) - 0.208953517) < 1e-8
    assert (
        contrast(changed["unmarked_middle"]) - contrast(yes["unmarked_middle"]) > 0.0003
    )
    folded = receipt["controls"]["folded"]["readings"][0]
    assert folded["origin"] == yes["origin"]
    assert (
        abs(contrast(folded["unmarked_middle"]) - contrast(yes["unmarked_middle"]))
        > 0.08
    )
    tweak = receipt["controls"]["compensated"]["readings"][0]
    assert tweak["far"] == yes["far"]
    assert contrast(yes["origin"])[1] - contrast(tweak["origin"])[1] > 0.00019


def test_integer_generalization():
    # Independently enumerate the eight odd-stop returns of an eight-edge path.
    p = [F(1 + i, 10) for i in range(8)]
    x = {0: F(1)}
    measured = []
    for n in range(15):
        y = {}
        for i, w in x.items():
            j = i + (1 if i % 2 == n % 2 else -1)
            z = w * p[min(i, j)] if 0 <= j <= len(p) else 0
            y[i] = y.get(i, 0) + w - z
            if z:
                y[j] = y.get(j, 0) + z
        x = y
        if n % 2 == 0:
            measured.append(x[0])
    assert r.recover(measured) == p
    with pytest.raises(ValueError):
        r.recover([F(1), F(1)])


def test_detector_errors():
    y = [F(1, 2), F(3, 8)]
    err = F(3, 10**6)
    bounds = r.infer(y, err)
    for a, b in product((-err, err), repeat=2):
        q = r.recover([y[0] + a, y[1] + b])
        assert all(lo <= x <= h for x, (lo, h) in zip(q, bounds, strict=True))
    lo = sum(r.duration(a) for a, _ in bounds)
    hi = sum(r.duration(b) for _, b in bounds)
    assert lo / hi > 0.999957 and hi / lo < 1.000043


def test_marking_before_one_contact():
    # Exact effect on arbitrary two-site inputs, including coherences.
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    p = np.diag([1, 0, 0])
    first = np.kron(p, np.eye(3))
    second = np.kron(np.eye(3), p)
    no = np.eye(9) - first
    for angle in (0.2, np.pi / 4, 1.2):
        u = np.cos(angle) * np.eye(9) + 1j * np.sin(angle) * swap
        raw = u.conj().T @ second @ u
        expect = first * np.sin(angle) ** 2 + second * np.cos(angle) ** 2
        assert np.max(abs(raw - expect)) > 0.1
        assert np.max(abs(first @ raw @ first + no @ raw @ no - expect)) < 1e-14
