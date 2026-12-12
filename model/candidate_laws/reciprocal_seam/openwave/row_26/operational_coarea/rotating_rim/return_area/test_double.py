"""Independent corner counts and dipole tests without the Collider checkout."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
DATA = json.loads((HERE / "double.json").read_bytes())
STEPS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def labels(side, joins):
    ids = np.arange(side**2)
    bonds = [(0, side), (side, 1), (1, 0)]
    for e in joins:
        a, b = bonds[e]
        ids[ids == ids[b]] = ids[a]
    # Give each cluster the index of its first member in the original order.
    keys = list(dict.fromkeys(ids))
    return np.array([keys.index(x) for x in ids])


def test_all_three_choices():
    assert (
        DATA["reference_sha256"]
        == sha256((HERE / "angular.json").read_bytes()).hexdigest()
    )
    for panel in DATA["panels"]:
        L = panel["side"]
        n = panel["signals"]["ports"]
        assert n == L**2 - 2
        i, j, b = np.array(panel["signals"]["ninths"]).T
        reported = np.zeros((9 * n, n), dtype=int)
        reported[i, j] = b
        assert len(b) == np.count_nonzero(reported)
        for pair in combinations(range(3), 2):
            key = labels(L, pair)
            count = np.bincount(key)
            assert count[0] == 3 and np.all(count[1:] == 1)
            expected = np.zeros_like(reported)
            for x, y in product(range(L), repeat=2):
                col = key[L * x + y]
                for a, c in STEPS:
                    m, u = divmod(x + a, L)
                    p, v = divmod(y + c, L)
                    row = (3 * (m % 3) + p % 3) * n + key[L * u + v]
                    expected[col, col] -= 3 // count[col]
                    expected[row, col] += 3 // count[row % n]
            np.testing.assert_array_equal(expected, reported)


def test_finite_dipoles_and_loss():
    for panel in DATA["panels"]:
        L = panel["side"]
        N = L**2
        w = 2 * np.pi * np.arange(L) / L
        x, y = np.meshgrid(w, w)
        d = np.column_stack([np.expm1(1j * z.ravel()) for z in (x, y)])[1:]
        lam = (abs(d) ** 2).sum(axis=1) + abs(d[:, 0] - d[:, 1]) ** 2
        gram = d.T.conj() @ (d / lam[:, None]) / N
        axes = np.array([[1, 0], [0.5, np.sqrt(0.75)]])
        np.testing.assert_allclose(
            gram, (N - 1) * (axes @ axes.T) / (3 * N), atol=1e-13, rtol=0
        )
        D = np.eye(2) / 6 + axes.T @ np.linalg.solve(gram.real, axes) / (9 * N)
        np.testing.assert_allclose(D, panel["speed_squared"], atol=5e-8, rtol=0)
        loss = N * (1 - 1 / (6 * np.sqrt(np.linalg.det(D))))
        assert abs(loss - 2 * N / (N + 1)) < 1e-12
        assert abs(loss - panel["loss"]) < 5e-6


def test_adjacent_trace_at_positive_widths():
    # Without a Bloch extrapolation, compare the full nonconstant spectra.
    for L in (4, 8):
        lap = np.zeros((L**2, L**2))
        for i, j in product(range(L), repeat=2):
            for a, b in STEPS:
                lap[L * i + j, L * i + j] += 1
                lap[L * i + j, L * ((i + a) % L) + (j + b) % L] -= 1
        spectra = []
        for edges in ([], [0], [0, 1]):
            key = labels(L, edges)
            lift = np.eye(key.max() + 1)[key] / np.sqrt(np.bincount(key))
            vals = np.linalg.eigvalsh(lift.T @ lap @ lift)
            assert abs(vals[0]) < 1e-13 and vals[1] > 0
            spectra.append(vals[1:])
        for s in (0.1, 0.45, 81 / 70):
            a, b, c = [sum(s / (v + s) ** 2) for v in spectra]
            assert a > b > c and abs((a - c) - 2 * (a - b)) < 1e-12
