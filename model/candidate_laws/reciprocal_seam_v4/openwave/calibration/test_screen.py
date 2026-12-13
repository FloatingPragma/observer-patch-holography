"""Direct registered evolution and the bank with the initial charge order marked."""

import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ...runner import check
from . import screen


def test_banks_and_clock_alignment():
    data = screen.read()
    check(data, json.loads(Path(screen.__file__).with_suffix(".json").read_bytes()))
    edges = ((2, 5), (5, 21))
    labels = {2: 5, 5: 1, 21: 1}
    for arm in data["responses"].values():
        h = np.array(arm["pattern"])
        gains = np.zeros(3)
        for sign, key in [(1, "plus"), (-1, "minus")]:
            initial = screen.Z[0] + sign * h
            sector = Sector(edges, labels, initial)
            assert list(sector.exterior) == arm[key]["exterior"]
            np.testing.assert_array_equal(sector.fluxes, screen.Z + sign * h)
            for j, offset in enumerate((0, -1, 2 * screen.N)):
                t = range(2 + offset, 2 * screen.N + offset + 1, 2)
                p = np.mean(
                    [abs(sector.evolve(i, screen.START)) ** 2 for i in t], axis=0
                )
                gains[j] += sign * (p @ np.array(sector.fluxes)) @ h / 4
                if not j:
                    np.testing.assert_allclose(p, arm[key]["lower"], atol=2e-12, rtol=0)
                    np.testing.assert_allclose(
                        p @ sector.fluxes, arm[key]["field"], atol=2e-12, rtol=0
                    )
            # Exact unitality gives the mixed-control result at all counts.
            gate = np.column_stack([sector.evolve(2, e) for e in np.eye(3)])
            np.testing.assert_allclose(gate @ gate.conj().T, np.eye(3), atol=1e-13)
            for n in [0, 1, 2, 31, 256]:
                p = np.mean([abs(sector.evolve(n, e)) ** 2 for e in np.eye(3)], axis=0)
                np.testing.assert_allclose(p, [1 / 3] * 3, atol=2e-13, rtol=0)
        assert abs(gains[0] - arm["gain"]) < 2e-12
        assert max(abs(gains[[0, 2]] - arm["limit"])) < arm["bound"]
        assert np.all(gains < 0.63) if h[1] == 1 else np.all(gains > 0.93)


def test_lowest_visible_line():
    a, b = screen.ops(np.zeros(2), np.pi / 4, 1 / 108)
    r, v = screen.modes(b @ a)
    for k in [1, 2]:

        def contrast(n):
            readings = []
            for z in [1, -1, -1j, 1j]:
                out = np.linalg.matrix_power(b @ a, n) @ (
                    (v[:, 0] + z * v[:, k]) / np.sqrt(2)
                )
                readings.append(abs(out[0]) ** 2)
            x, y, u, w = readings
            return (x - y + 1j * (u - w)) / 2

        assert abs(contrast(0)) > 0.1
        assert abs(contrast(1) / contrast(0) - r[k] / r[0]) < 1e-13
