"""Direct pair evolution, measurement controls and the signed shear."""

import json
from itertools import product

import numpy as np
import pytest

from . import shear_source as m
from . import guide_control as guides


def native_marks():
    # Return the two individual profiles by explicit inverse sweeps.
    size, tap = m.s.field.geometry(2 * m.H)
    pilots = np.zeros((size, 2), complex)
    pilots[tap : tap + 4] = m.s.field.PILOTS
    pair = np.array([[m.s.A, m.s.B], [m.s.B, m.s.A]])
    sweep = np.kron(np.eye(size // 2), pair)
    sweep[1:-1] = np.kron(np.eye(size // 2 - 1), pair) @ sweep[1:-1]
    waves = [pilots]
    for _ in range(2 * m.H):
        waves.append(sweep.conj().T @ waves[-1])
    out = []
    for drive in m.envelope():
        # Full tensor of the blank and guide marks, no transfer lookup.
        signal = sum(
            k * np.outer(v[:, 0], v[:, 1]) for k, v in zip(drive, waves, strict=True)
        )
        memory = np.zeros((size + 1, size + 1), complex)
        memory[-1, -1] = 1 / np.sqrt(2)
        memory[:-1, :-1] = -1j * signal / (np.sqrt(2) * np.linalg.norm(signal))
        means = []
        for x in waves:
            # Two local +/- results on the tap and parked reference.
            # Scores outside the tap subspaces are zero.
            signed = 0.0
            for a, b in product(m.SIGNS, repeat=2):
                row = np.r_[a * x[:, 0], 1] / np.sqrt(2)
                col = np.r_[b * x[:, 1], 1] / np.sqrt(2)
                signed += a * b * abs(row.conj() @ memory @ col.conj()) ** 2
            means.append(signed)
        out.append(means)
    return np.array(out)


def test_raw_and_calibration():
    observed = native_marks()
    table, scales = m.response()
    np.testing.assert_allclose(observed, table, atol=3e-14, rtol=0)
    np.testing.assert_allclose(m.calibration(observed), scales, atol=1e-12, rtol=0)
    with pytest.raises(ValueError):
        m.probe(table, 0, [0.001, 0, 0])
    with pytest.raises(ValueError):
        m.probe(table, 0, [0, 0, 0.125])
    # First returning vector in the independent adaptive experiment is
    # one sweep after our first. The common time translation preserves norms.
    v = guides.returns(m.H + 1)
    for f, g in zip(m.envelope(), scales, strict=True):
        assert abs(1 / m.N / np.linalg.norm(v @ f) - g) < 1e-12


def test_interference_and_loss():
    table, c = m.response()
    point = m.SIDE * np.array([1, 1, 0])
    other = m.SIDE * np.array([1, 0, 1])
    for sign in m.SIGNS:
        value = m.coincidence(table, point, other, sign)
        expected = sign * 2 * c.prod() * m.contrast(point, other)
        assert abs(value - expected) < 1e-14
        assert abs(m.coincidence(table, point, other, sign, True)) < 1e-14
    # Held pair on the same grid, without fitting either gain to this comparison.
    a = m.SIDE
    point, other = a * np.array([1, -1, 1]), a * np.array([0, 1, -1])
    for sign in m.SIGNS:
        held = m.coincidence(table, point, other, sign)
        assert abs(held - sign * 2 * m.panel()["sides"][0]["plus"]) < 1e-14
        assert abs(m.coincidence(table, point, other, sign, True)) < 1e-14
    # Every point on this lattice, including all four corners.
    for p in product((-m.SIDE, 0, m.SIDE), repeat=3):
        assert abs(m.contrast(p, p)) < 1e-16
        tensor = np.zeros((3, 3))
        for i, j in product(range(3), repeat=2):
            e = m.STEP * np.eye(3)
            # Use the analytic interpolation for visitor positions outside
            # the central difference window.
            tensor[i, j] = sum(
                a * b * m.contrast(p + a * e[i], p + b * e[j])
                for a, b in product(m.SIGNS, repeat=2)
            ) / (4 * m.STEP**2)
        x, y, _ = p
        np.testing.assert_allclose(
            tensor,
            [[0, 0, -y / 2], [0, 0, x / 2], [-y / 2, x / 2, 0]],
            atol=1e-14,
            rtol=0,
        )


def test_disjoint_imitator():
    # Spatial profiles with disjoint supports give one covariance column
    # times one unknown factor at any new point. Check every old column.
    a = m.SIDE
    old = set()
    for i, j in ((0, 1), (1, 0)):
        for u, v in product(m.SIGNS, repeat=2):
            p = u * np.eye(3)[j]
            for k in (i, 2):
                old.add(tuple(p + v * np.eye(3)[k]))
    old.update(((1, 0, 0), (1, 1, 0), (1, -1, 1), (0, 1, -1)))
    cols = np.array([a * np.array(p) for p in sorted(old)])
    matrix = np.array([[m.contrast(x, y) for y in cols] for x in cols])
    # A valid signed contrast of positive wave covariances.
    d, v = np.linalg.eigh(matrix)
    np.testing.assert_allclose((v * d) @ v.T, matrix, rtol=0, atol=1e-17)
    np.testing.assert_allclose(matrix.diagonal(), 0, atol=1e-17)
    indices = [sorted(old).index((1, u, 0)) for u in (1, -1)]
    raw = native_marks()
    obs = np.array([r["measured"] for r in m.oblique(raw, m.calibration(raw))])
    np.testing.assert_allclose(
        obs, -(a**3) * np.array([1 / 6, 1 / 2]), atol=1e-15, rtol=0
    )
    distances = []
    for c in matrix[indices, :].T:
        # Distance in sup norm from a line with direction c.
        if np.allclose(c, 0):
            distances.append(abs(obs).max())
        else:
            distances.append(abs(obs[0] * c[1] - obs[1] * c[0]) / np.sum(abs(c)))
    assert abs(min(distances) - a**3 / 6) < 1e-15


def test_all_sides():
    old = json.loads(m.OUT.read_text())
    new = m.report()
    for d in (old, new):
        assert abs(d["circulation"] - 4 * m.SIDE**2) < 1e-14
        for row in d["sides"]:
            assert abs(row["orientation"] * row["value"] - m.SIDE / 2) < 1e-14
            assert 0.00333 < abs(row["plus"] - row["minus"]) < 0.00334
        np.testing.assert_allclose(d["boosts"], [m.SIDE, -m.SIDE], rtol=0, atol=1e-14)
        assert 0.28786 < d["regional_scaled"][1]["slopes"][0] < 0.28787
    for k in ("scales", "calibration"):
        np.testing.assert_allclose(old[k], new[k], rtol=1e-12, atol=1e-13)
