"""Check the Q comparison without assuming a four-word input."""

import json
from itertools import combinations
from math import sqrt

import numpy as np

from . import q_support as s


def close(x, y):
    np.testing.assert_allclose(x, y, atol=5e-13, rtol=0)


def test_effects_on_full_hermitian_basis():
    _, flux, first, both = s.setup()
    eye = np.eye(6, dtype=complex)
    close(first.conj().T @ first, eye)
    close(both.conj().T @ both, eye)
    # Six diagonal and thirty independent real and imaginary comparisons.
    inputs = list(eye) + [
        (x + phase * y) / sqrt(2) for x, y in combinations(eye, 2) for phase in (1, 1j)
    ]
    for x in inputs:
        a, b, c, d, e, f = x
        defects = np.array([abs(a + d) ** 2, abs(b - c) ** 2]) / 2
        z = s.study(x, flux, first, both)
        close(z["recovered"], defects)
        close(z["outside"], sum(defects) + abs(e) ** 2 + abs(f) ** 2)
        assert z["outside"] <= z["upper"] + 1e-13
        B, C = (first @ x)[1:3]
        close(sum(z["Q"][2][1:3]), defects[0] + abs(B - C) ** 2 / 2)


def test_ordinary_aliases():
    _, flux, first, both = s.setup()
    rows = {k: s.study(x, flux, first, both) for k, x in s.examples(first).items()}
    target, other = rows["plus"], rows["reversed"]
    close(target["Q"][1:], other["Q"][1:])
    close(1 - other["outside"], (sum(abs(first[i, i]) ** 2 for i in (1, 2)) - 1) ** 2)
    assert other["leakage"] > 0.99999
    assert 0 < target["upper"] < 0.000409
    assert target["upper_at_001"] < 0.00865
    a, b = rows["parallel"], rows["crossed"]
    close(a["Q"], b["Q"])
    close(a["Q"][:2], [[0, 0.25, 0.25, 0.25, 0.25]] * 2)
    close(a["Q"][2], [0.5, 0, 0, 0.25, 0.25])
    assert b["outside"] - a["outside"] > 0.254
    assert abs(a["phased"][0][0] - b["phased"][0][0]) > 0.12


def test_receipt():
    actual = s.report()
    saved = json.loads(s.OUT.read_text())
    assert actual["manifest"] == saved["manifest"]
    assert list(actual["words"]) == saved["words"]
    assert list(actual["ninths"]) == saved["ninths"]
    for name, z in actual["cases"].items():
        for key, value in z.items():
            close(value, saved["cases"][name][key])
