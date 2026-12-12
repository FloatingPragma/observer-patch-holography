"""Checks from real records, the periodic field recurrence and elementary triangles."""

import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.dual import (
    records as f,
    survey as s,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "survey.json").read_text())
SMALL = json.loads((HERE / "records.json").read_text())


def test_finite_counters():
    q = SMALL["counters"]
    estimated = f.infer(q)
    s.ruler.check(estimated, SMALL["derived"])
    # Solve the same difference using a mean-zero direct solve.
    xy, links = f.wiring()
    L = 6 * np.eye(f.SIZE) + 1 / f.SIZE
    L[np.arange(f.SIZE)[:, None], links] -= 1
    p = np.linalg.solve(L, f.bond(4))
    idx = ((xy[:, None, :] - xy[None, :, :]) % f.SIDE) @ [f.SIDE, 1]
    blank = p @ np.array(q["dark"])[idx] @ p
    # Independently evolve both real kernels, with the transverse imaginary
    # part starting from the periodic inverse, not a causal electric kick.
    E, G = s.mesh.grid(f.SIDE)

    def lap(z):
        return sum(np.roll(z, u, axis=(0, 1)) - z for u in s.mesh.U)

    def project(z):
        return 2 * z[4, 0] - z[3, 0] - z[5, 0]

    previous = G.astype(complex)
    cur = G + lap(G) / 18 + 1j * E / 108
    values = []
    for _ in range(9):
        values.append(project(cur))
        previous, cur = cur, 2 * cur - previous + lap(cur) / 9
    np.testing.assert_allclose(blank, -2 * np.log(q["gap"]) / 16, atol=1e-14, rtol=0)
    for row, test in zip(q["rows"], estimated, strict=True):
        C = np.array(row["columns"])
        diff = (p @ C) @ np.linalg.solve(C[row["pivots"]], C.T @ p)
        z = values[row["lag"] - 1]
        expected = 4 * 16 * z.real * z.imag / blank
        np.testing.assert_allclose(
            [diff / q["gap"] / blank, test["ratios"][-1]], expected, atol=2e-11, rtol=0
        )
    assert abs(estimated[0]["local"]) < 1e-16
    assert np.max(abs(np.array(estimated[0]["ratios"][:3]))) < 1e-16
    assert estimated[0]["ratios"][3] > 1e-6
    assert estimated[0]["ratios"][-1] > 0 > estimated[1]["ratios"][-1]


def test_triangles_and_projection():
    for label, rows in DATA.items():
        for z in rows:
            radius = np.asarray(z["radii"])
            edges = np.asarray(z["one"])
            m = np.asarray(z["metric"])
            h = z["H"]
            # Average the three reversed pairs and invert the three independent
            # squared lengths without a regression.
            a, b, c = ((edges[:, :3] + edges[:, 3:]) / 2).T
            np.testing.assert_allclose(
                m,
                np.array([a, (b - c) / np.sqrt(3), (2 * b + 2 * c - a) / 3]).T,
                rtol=0,
                atol=1e-16,
            )
            if z["wait"] == 16:
                assert z["length"] > 1e-9
                continue
            if z["wait"] == 80:
                assert z["length"] > 8e-4 and m[0, 0] < 0
                continue
            assert np.all(m[:, 0] * m[:, 2] > m[:, 1] ** 2)
            assert abs(z["length"] / z["prediction"] - 1) < 0.0004
            assert max(u["error"] for u in z["tests"]) < 7e-5
            assert max(z["harmonic_errors"]) < 3e-9
            for t in z["tests"][:2]:
                assert abs(t["variance"] - t["squared_displacement"]) < 1e-9
            chord = z["tests"][2]
            assert chord["variance"] < 1.65 < chord["squared_displacement"]
            # A known pure shift of the radial origin must not affect the result.
            shift = m.copy()
            shift[:, 2] += h / radius
            assert abs(s.ruler.flux(radius, shift) - z["length"]) < 1e-15
            m[:, 0] -= h / radius
            assert abs(s.ruler.flux(radius, m) - z["length"] + h / 2) < 1e-15


def test_pole_and_early_terms():
    z, w = np.polynomial.legendre.leggauss(48)
    angle = (1 + z) * np.pi / 4
    t = np.sin(angle)
    radial = np.pi / 2 + np.pi / 4 * (w @ (-2 * t**3))
    lateral = np.pi / 4 * (w @ (2 * t * np.cos(angle) ** 2))
    assert abs(radial - np.pi / 2 + 4 / 3) < 1e-13
    assert abs(lateral - 2 / 3) < 1e-13
    for row in DATA["fine"][:2]:
        pred = np.array([radial, 0, lateral]) * 2 / np.pi
        values = np.array(row["metric"]) * np.array(row["radii"])[:, None] / row["H"]
        assert abs(values - pred).max() < 5.2e-5
