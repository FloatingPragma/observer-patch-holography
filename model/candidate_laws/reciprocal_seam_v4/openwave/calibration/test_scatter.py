"""Independently exponentiate two-body generators, then reverse all phases."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ...runner import check
from ..consensus.flight import bank, generator
from . import scatter


def test_saved():
    check(
        scatter.read(),
        json.loads(Path(scatter.__file__).with_suffix(".json").read_bytes()),
    )


def test_direct_exponential():
    data = json.loads(scatter.SOURCE.read_bytes())
    saved = json.loads(Path(scatter.__file__).with_suffix(".json").read_bytes())
    x, y = np.triu_indices(44, 1)
    pairs = list(zip(x, y, strict=True))
    matrices = [
        generator(bank(pairs, layer), len(x), False) for layer in data["layers"]
    ]

    def launch(i, c):
        return np.where(abs(i - c) < 4, np.sin(np.pi * (4 + i - c) / 8) / 2, 0)

    k = np.pi * np.array([1 / 4, -1 / 4, 1 / 6, -1 / 6])
    v = (launch(x, 15) * launch(y, 28))[:, None] * np.exp(1j * np.outer(13 + x - y, k))
    ref = np.full(len(x), 1 / np.sqrt(len(x)))
    # Independent free motion from two separately evolved one-upper envelopes.
    i = np.arange(44)
    left = launch(i, 15)[:, None] * np.exp(1j * np.outer(i - 15, k))
    right = launch(i, 28)[:, None] * np.exp(-1j * np.outer(i - 28, k))
    for t in range(60):
        group = t % len(matrices)
        v = expm_multiply(-1j * matrices[group], v)
        for e in data["layers"][group]:
            for arm in (left, right):
                delta = (1 + 1j) / 2 * (arm[e] - arm[e + 1])
                arm[e] -= delta
                arm[e + 1] += delta
    far = y - x >= 7
    free = left[x] * right[y] - left[y] * right[x]
    z = (free[far].conj() * v[far]).sum(axis=0)
    for col, row in enumerate(saved["comparisons"][-1]["runs"]):
        assert abs(z[col] - complex(*row["reading"])) < 1e-12
        assert abs(z[col] - complex(*row["prediction"])) < 1e-12
        mask = (x == 15) & (y == 28)
        # A simultaneous conjugation of source and propagator is invisible
        # to every original address count. Fixed +/-i references resolve it.
        for reverse, a in enumerate([v[:, col], v[:, col].conj()]):
            np.testing.assert_allclose(
                abs(a) ** 2, abs(v[:, col]) ** 2, atol=2e-13, rtol=0
            )
            f = [
                float(abs((ref + b * a)[mask][0]) ** 2 / w)
                for b, w in zip([1, -1, 1j, -1j], row["weights"], strict=True)
            ]
            if not reverse:
                np.testing.assert_allclose(f, row["example_15_28"], atol=2e-13, rtol=0)
            else:
                np.testing.assert_allclose(
                    f, np.array(row["example_15_28"])[[0, 1, 3, 2]], atol=2e-13, rtol=0
                )


def test_resolved():
    data = json.loads(Path(scatter.__file__).with_suffix(".json").read_bytes())
    for row in data["comparisons"][0]["runs"]:
        assert abs(row["radians"]) < 1e-12
    for row in data["comparisons"][1]["runs"]:
        assert max(row["direct_bound"], row["prediction_bound"]) < 0.009
        if row["direction"] == "inward":
            assert row["reading"][1] > 0.21
            assert row["reading"][0] < -0.25
        else:
            assert abs(row["radians"]) < 0.0008
