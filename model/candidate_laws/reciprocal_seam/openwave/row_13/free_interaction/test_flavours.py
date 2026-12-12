"""Direct charge-indicator design and coherent controls on both full word sets."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import pytest
from .test_basis import inputs, launch, source, SITES


def receipt():
    return json.loads((Path(__file__).parent / "flavours.json").read_bytes())


def four(rows, layout, pattern, spare):
    i, j, k, z = rows
    groups = layout["groups"]
    (upper,) = [t for t in groups if set(t).isdisjoint(rows)]
    words = np.zeros((4, 80), int)
    words[:, SITES] = 1
    for v, (p, q) in enumerate(product((i, j), (k, z))):
        words[v, [p, q, upper[spare]]] = pattern
    words[:, 9] = -words[:, SITES].sum(axis=1)
    assert np.all((words[:, 9] == 0) | (words[:, 9] == -3))
    return words


def coefficients(words):
    m = words[:, SITES]
    A = np.vstack(
        [
            np.array(
                [(m[:, a] == x) & (m[:, b] == y) for a, b in combinations(range(9), 2)]
            )
            for x, y in product((-3, 0), repeat=2)
        ]
    )
    return A @ np.array([1, -1, -1, 1])


@pytest.mark.parametrize("case", ["original", "alternative"])
def test_rank(case):
    d = receipt()
    rows = []
    for typ, patterns in [
        ("symmetric", [(-3, -3, 0), (0, 0, -3)]),
        ("ordered", [(-3, 0, -3)]),
    ]:
        for v in patterns:
            for n, *t in d[case][typ]["settings"]:
                rows.append(coefficients(four(t, d["layouts"][n], v, 0)))
    M = np.array(rows)
    assert M.shape == (109, 144) and np.linalg.matrix_rank(M) == 109
    # Test integer recovery (including arbitrary phase wraps) on every row.
    pinv = np.linalg.pinv(M)
    pool = []
    for i, j, k, z in (
        (i, j, k, z)
        for i, j in combinations(SITES, 2)
        for k, z in combinations(SITES, 2)
        if len({i, j, k, z}) == 4
    ):
        for x, y in product((-3, 0), repeat=2):
            words = np.zeros((4, 80), int)
            words[:, SITES] = 1
            for n, (p, q) in enumerate(product((i, j), (k, z))):
                words[n, [p, q]] = x, y
            pool.append(coefficients(words))
    B = np.array(pool)
    lift = B @ pinv
    np.testing.assert_allclose(lift @ M, B, atol=1e-11)
    scale = 3 if case == "original" else 1
    assert np.isclose(np.max(np.abs(lift - lift.round())), 0 if scale == 1 else 1 / 3)
    assert np.array_equal(np.rint(scale * lift).astype(int) @ M, scale * B)


@pytest.mark.parametrize("index", range(4))
def test_pointers(index):
    d = receipt()
    layout = d["layouts"][index]
    f, _ = launch.complete()
    src, g = source()
    assert d["archive_sha256"] == src["sphere_sha256"]
    initial, cols, G = inputs(f, g)
    control = d["control"]
    for a, b in combinations(layout["groups"], 2):
        for t in (x + y for x, y in product(combinations(a, 2), combinations(b, 2))):
            for pattern in [
                (-3, -3, 0),
                (0, 0, -3),
                (-3, 0, -3),
                (-3, 0, 0),
                (0, -3, -3),
                (0, -3, 0),
            ]:
                for s in range(3):
                    words = four(t, layout, pattern, s)
                    work = ((words @ G.T) ** 2).sum(axis=1) / 18
                    amplitudes = initial + words @ cols
                    R = float(F(layout["radii"][int(words[0, 9] != 0)]))
                    assert max((abs(amplitudes) ** 2) @ (2 * f.nu)) * 18 <= R**2 + 1e-12
                    kick = (1 - pattern[0]) * (cols[t[0]] - cols[t[1]])

                    def angle(n):
                        x, y = (
                            amplitudes[:2] * f.phase ** (10 + n),
                            amplitudes[2:] * f.phase ** (10 + n),
                        )
                        assert (
                            min(np.exp(-0.5 * (abs(x + kick - y) ** 2).sum(axis=1)))
                            >= d["visibility_lower"] / d["unit"]
                        )
                        off = (x.conj() * kick + y.conj() * (x + kick)).sum(axis=1).imag
                        return (off - n * (work[:2] - work[2:]) / 6) @ np.array([1, -1])

                    theta = angle(1) - angle(0)
                    assert (
                        abs(theta + work @ np.array([1, -1, -1, 1]) / 6)
                        < d["phase_error_upper"] / d["unit"]
                    )
                    if (
                        index == 1
                        and list(t) == control["pairs"]
                        and pattern[:2] == (-3, 0)
                    ):
                        increase = (
                            ((words[:, 6] == -3) & (words[:, 7] == 0))
                            @ np.array([1, -1, -1, 1])
                            / 50
                        )
                        assert increase == 0.02
                        assert abs(theta - increase / 6 - control["added_phase"]) < 3e-6


def test_unknown_pair_costs_and_spectator():
    # The design is independent of fitting the grounded inverse. Verify it on
    # arbitrary nine-by-nine interactions with nonzero C and one-body entries.
    rng = np.random.default_rng(357)
    table = rng.integers(-999, 1000, (36, 3, 3))
    indices = list(combinations(range(9), 2))
    residual = (
        (table[:, 1:, 1:] - table[:, 1:, :1] - table[:, :1, 1:] + table[:, :1, :1])
        .transpose(1, 2, 0)
        .reshape(-1)
    )
    d = receipt()
    for s in range(3):
        for layout, i, j, k, z in d["alternative"]["ordered"]["settings"]:
            words = four((i, j, k, z), d["layouts"][layout], (-3, 0, -3), s)
            values = np.select(
                [words[:, SITES] == -3, words[:, SITES] == 0], [1, 2], default=0
            )
            costs = sum(
                table[r, values[:, a], values[:, b]] for r, (a, b) in enumerate(indices)
            )
            assert coefficients(words) @ residual == costs @ np.array([1, -1, -1, 1])
    # Add one genuine three-site effect. The signal depends on the spectator.
    vals = []
    for s in range(3):
        words = four((6, 10, 7, 36), d["layouts"][1], (-3, 0, -3), s)
        vals.append(
            ((words[:, 6] == -3) & (words[:, 7] == 0) & (words[:, 20] == -3))
            @ np.array([1, -1, -1, 1])
        )
    assert vals == [1, 0, 0]
