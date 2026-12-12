"""Independent geometry, calibration and dressed kinetic checks."""

from itertools import combinations
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield import (
    kinetic as k,
)

r = k.r


def test_inventory():
    sites, edges, stocks = k.inventory()
    assert len(sites) == 40 and len(edges) == 37
    assert stocks.count(r.LOWER) == 2 and stocks.count(k.GREEN) == 10
    points = np.array(sites) @ np.array([[1, 0], [0.5, np.sqrt(3) / 2]]) / 3
    axis = np.array([0.5, np.sqrt(3) / 2])
    np.testing.assert_allclose(points[:4] @ axis, r.Y, atol=1e-15)
    adjacent = [
        (i, j)
        for i, j in combinations(range(len(sites)), 2)
        if i < 16
        and abs(np.linalg.norm(points[j] - points[i]) - 1 / np.sqrt(3)) < 1e-14
    ]
    assert adjacent == edges
    for i in range(16):
        assert sum(i in edge for edge in edges) == 3
    assert [stocks[j - 4] for i, j in edges if i < 4 <= j] == [4, 4, 3, 3, 4, 4]


def test_dressed_paths():
    # Independent 12-word internal double commutator. Compare its complete
    # symbol with all the 37-contact paths, including the auxiliary lowers.
    rng = np.random.default_rng(7426)
    Z = np.diag([r.Y[w.index(r.RED)] for w in r.WORDS])
    for blue in (-1, 1):
        edges, work, response = k.resolve(blue)
        for _ in range(8):
            theta = rng.normal(size=len(edges))
            angles = [theta[edges.index((i, i + 1))] for i in range(3)]
            H = r.generator(angles)
            V = 1j * (H @ Z - Z @ H)
            A = 1j * (H @ V - V @ H)
            B = 1j * (V @ Z - Z @ V)
            # Allow independent phase on every charge word. The two
            # all-inner alternatives have exactly the same charge word.
            gauss = rng.normal(size=len(edges))
            alpha, beta = [4 * gauss[edges.index(e)] for e in [(0, 1), (2, 3)]]
            state = (
                r.packet(0, blue)
                / 2
                * np.exp(
                    1j
                    * np.array(
                        [
                            (alpha if w[0] == r.BLUE else 0)
                            - (beta if w[3] == r.BLUE else 0)
                            for w in r.WORDS
                        ]
                    )
                )
            )
            phi = theta - gauss
            full_a = sum(x * np.exp(1j * (phi @ d)) for d, x in response.items())
            full_b = -sum(
                x * dx**2 * np.exp(1j * (phi @ d)) for (dx, d), x in work.items()
            )
            full_v = sum(
                1j * x * dx * np.exp(1j * (phi @ d)) for (dx, d), x in work.items()
            )
            for op, value in [(A, full_a), (B, full_b), (V, full_v)]:
                np.testing.assert_allclose(
                    np.vdot(state, op @ state), value, atol=1e-14, rtol=0
                )


def test_hand_and_sign():
    F = json.loads((r.HERE / "readings.json").read_text())["fine"]["gap"]
    for blue in (-1, 1):
        record = k.calibrate(blue)
        # 34 additional contacts, of which two green-green swaps are quiet.
        expected = [
            16 + 1.5 - blue * F / 2 - np.cos(x / 2) / 4
            for x in (0, np.pi, -np.pi, 2 * np.pi)
        ]
        np.testing.assert_allclose(record["bins"], expected, rtol=0, atol=1e-14)
        assert record["mobility"] == 1 / 16
        assert record["weights"] == [blue / 16, -blue / 16]
