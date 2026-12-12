"""Check the sharp extremum, the angular control and failed hidden labels."""

from itertools import product
import json
from math import pi

import numpy as np
import sympy as sp

from . import read as r


def test_replay():
    assert r.result() == json.loads((r.HERE / "record.json").read_bytes())


def axes():
    return np.array([r.ports.trial(i)[0] for i in r.P])


def test_all_subsets_directly():
    choices = np.array(list(product([0, 1], repeat=12)))
    score = np.linalg.norm(choices @ axes(), axis=1) - choices.sum(axis=1) / 2
    top = np.abs(score - score.max()) < 1e-10
    assert {tuple(np.flatnonzero(s)) for s in choices[top]} == set(r.FACES)
    assert abs(score.max() - (r.D - 1.5)) < 1e-12
    assert score.max() - max(score[~top]) > 0.13
    # Twelve separate calibrated preparations violate a single-label bound.
    assert 12 * (0.25 - 0.03) - 6 * (0.25 + 0.03) > score.max()


def test_eight_extra_scalar_readings():
    # Independent checks on the calibrated numerical frame.
    M = sp.Matrix([[int(i in f) for f in r.FACES] for i in r.P])
    assert M.rank() == 12
    m = np.array(M, dtype=float)
    frame = axes()
    centers = (m.T @ frame) / r.D
    rows = list(m)
    for i, j in r.EXTRA:
        rows.append(m[i] * (centers @ frame[j]))
    w = np.array([0.25] * 12 + [float(f"{row.mean():.12g}") for row in rows[12:]])
    np.testing.assert_allclose(np.linalg.solve(rows, w), 0.05, atol=1e-10, rtol=0)
    assert all(
        np.linalg.matrix_rank(np.delete(rows, i, axis=0)) == 19 for i in range(20)
    )
    # A nonuniform perturbation can keep all 12 counts unchanged.
    direction = np.array(M.nullspace()[0], dtype=float).ravel()
    other = 0.05 + direction * 0.02 / max(abs(direction))
    assert min(other) > 0
    np.testing.assert_allclose(m @ other, 0.25, atol=1e-12)
    assert np.max(abs(np.array(rows)[12:] @ other - w[12:])) > 0.0001


def test_uniform_triangular_survey():
    # Project a planar triangle onto the sphere and integrate by quadrature.
    a, b, c = axes()[list(r.FACES[0])]
    x, w = np.polynomial.legendre.leggauss(36)
    u = (x + 1)[:, None] / 2
    v = (x + 1)[None, :] / 2
    q = (1 - u)[..., None] * a + u[..., None] * (
        (1 - v)[..., None] * b + v[..., None] * c
    )
    norm = np.linalg.norm(q, axis=2)
    area = np.outer(w, w) * u * abs(np.linalg.det([a, b, c])) / (4 * norm**3)
    n = np.sum(q * (area / norm)[..., None], axis=(0, 1)) / area.sum()
    expected = json.loads((r.HERE / "record.json").read_bytes())
    assert abs(area.sum() - pi / 5) < 1e-12
    assert abs(np.linalg.norm(n) - expected["angular_face_mean"]) < 1e-11
    assert abs(a @ n - expected["angular_star_mean"]) < 1e-11
    assert np.linalg.norm(n) < 0.95


def test_altered_comparison_and_excess():
    # Opposite points on a biased common preparation cannot sharpen a cap.
    for f in (0.25, 0.05, 0.5):
        z = (np.arange(2000) + 0.5) / 1000 - 1
        accept = z > 1 - 2 * f
        assert abs(z[accept].mean() - (1 - f)) < 1e-12
        assert np.mean(z * accept) < f
    for row in r.pulse_checks()[1]:
        f = row["fraction"]
        assert f > 0 and abs(row["signed_sum_excess"] / f**2 - 1) < 2e-11
