"""Independent integer sign filter, complete pair coverage and held-out comparisons."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import area_action as a


def test_exact_three_delays():
    ident = sp.eye(27)
    left = ident.extract([a.WORDS.index((x, z, y)) for x, y, z in a.WORDS], range(27))
    right = ident.extract([a.WORDS.index((y, x, z)) for x, y, z in a.WORDS], range(27))
    alt = ident - left - right - left * right * left + left * right + right * left
    assert alt * alt == 6 * alt and alt.trace() == 6
    # V2 is twice the sweep after removing the agreed phase.
    i = sp.I
    v2 = (-i * (ident + i * right) * (ident + i * left)).applyfunc(sp.expand)
    observed = ((v2 - 2 * ident) * (3 * v2 + i * (4 * ident - v2 * v2))).applyfunc(
        sp.expand
    )
    assert observed == 4 * alt
    assert np.allclose(np.array(alt).astype(int), 6 * (np.eye(27) - a.triple()))
    for j in range(2):
        result = a.pair(6 * np.eye(27) - np.array(alt).astype(int), j)
        np.testing.assert_array_equal(result, 18 * a.EVEN + 16 * a.ODD)


def basis(n):
    e = np.eye(n)
    yield from e
    for i, j in combinations(range(n), 2):
        yield (e[i] + e[j]) / np.sqrt(2)
        yield (e[i] + 1j * e[j]) / np.sqrt(2)


def test_observer_directions():
    p = a.triple()
    moments, predicted = a.delayed(a.layer_matrices())
    coeff = np.array([-2j, -3 + 2j, 3 + 2j, -2j]) / 6
    for j in range(2):
        probes = [a.project(np.kron(x, y)) for x in basis(3) for y in basis(3)]
        assert np.linalg.matrix_rank(np.reshape(probes, (81, 81))) == 81
        rows = []
        for probe in probes:
            launch = a.lift(probe, j) / 3
            delayed = 1 - sum(
                c * np.trace(launch @ u) for c, u in zip(coeff, moments, strict=True)
            )
            assert abs(delayed - np.trace(launch @ predicted)) < 1e-13
            assert abs(delayed - 26 * np.trace(probe @ a.pair(p / 26, j)) / 3) < 1e-13
            rows.append((p @ a.lift(probe, j) @ p).reshape(-1))
        assert np.linalg.matrix_rank(np.stack(rows)) == 81


def test_full_quantum_variation_and_control():
    def entropy(r):
        return -sum(x * np.log(x) for x in np.linalg.eigvalsh(r))

    rng = np.random.default_rng(20)
    p = a.triple()
    for j in range(2):
        for _ in range(5):
            v = rng.normal(size=(27, 27)) + 1j * rng.normal(size=(27, 27))
            d = p @ (v + v.conj().T) @ p
            d -= d.trace() * p / 26
            d /= np.linalg.norm(d)
            q = a.pair(d, j)
            h = 1e-5
            for ref, k in [(p / 26, np.log(9 / 8)), (np.eye(27) / 27, 0)]:
                r = a.pair(ref, j)
                observed = (entropy(r + h * q) - entropy(r - h * q)) / (2 * h)
                assert abs(observed - k * np.trace(q @ a.ODD)) < 1e-9


def test_scalar_readout_and_reverse():
    result = a.read()
    a.check_chart(False)
    saved = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
    assert saved["manifest_sha256"] == result["manifest_sha256"]
    x = np.eye(3)
    u, v = [(x + 1j * x[perm]) / np.sqrt(2) for perm in [[0, 2, 1], [1, 0, 2]]]
    d = -np.outer(x[0], x[1]) - np.outer(x[1], x[0])
    for sweep, expected in [(v @ u, -0.5), (u @ v, 0)]:
        assert abs((sweep @ d @ sweep.conj().T)[0, 0] - expected) < 1e-13
    for r in (result, saved):
        for n, expected in enumerate(([0, 1], [0, 0.5], [0.75, 0.5])):
            np.testing.assert_allclose(
                r["variation"][n]["odd_derivatives"], expected, atol=1e-13, rtol=0
            )
        np.testing.assert_allclose(
            r["variation"][2]["marker_at_0"],
            [1 / 3 - 1 / 104, 1 / 3 + 1 / 104],
            rtol=0,
            atol=1e-13,
        )
