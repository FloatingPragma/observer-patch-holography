"""Independent contractions and a blind Euclidean control."""

import json

import numpy as np
import sympy as sp

from . import screen_curvature as sc


def test_registered_blanks_and_moving_control():
    data = sc.source.read()
    x, measured = sc.blank(data)
    exact = np.sum((x[:, None] - x[:5]) ** 2, axis=2)
    # The common unit from a rounded ratio affects the largest chords most.
    np.testing.assert_allclose(measured, exact, atol=1e-9, rtol=5e-11)
    np.testing.assert_allclose(sc.contrasts(measured), 0, atol=2e-9)
    stored = json.loads(sc.OUT.read_text())
    for key, val in sc.receipt().items():
        if key not in ("blank_residual_max", "synthetic"):
            assert stored[key] == val
    assert max(stored["blank_residual_max"]) < 2e-9
    a, b, old = sc.synthetic(x)
    target = np.eye(3) - np.outer([1, 2, 3], [1, 2, 3]) / 14
    assert max(stored["synthetic"]["max_entry_error"]) < 2e-7
    for m in (a, b, stored["synthetic"]["ricci"]):
        np.testing.assert_allclose(m, target, atol=2e-7, rtol=0)
    for val in (old, stored["synthetic"]["naive_xy"]):
        assert abs(val - (27 / 14 - 6 * np.sqrt(3))) < 2e-7
    assert abs(stored["synthetic"]["scalar"] - 2) < 5e-7


def test_exact_rank_and_all_six_forms():
    sites, _ = sc.blank(sc.source.read())
    integer = np.rint(sites[:5] / np.sqrt([3, 1, 1])).astype(int)
    wedges = [np.cross(integer[i], integer[j]) for i, j in sc.PAIRS]
    rows = [
        [x * x, y * y, z * z, 2 * x * y, 2 * x * z, 2 * y * z] for x, y, z in wedges
    ]
    assert abs(sp.Matrix(rows).det()) == 8 * 12 * 12
    # Independent Ricci form of the squared-distance perturbation.
    for i, j in zip(*np.triu_indices(3), strict=True):
        ric = np.zeros((3, 3))
        ric[i, j] = ric[j, i] = 1

        def change(x, y):
            a, b, c = x @ x, y @ y, x @ y
            return (
                -(
                    b * (x @ ric @ x)
                    + a * (y @ ric @ y)
                    - 2 * c * (x @ ric @ y)
                    - np.trace(ric) * (a * b - c * c) / 2
                )
                / 3
            )

        d = np.array([[change(x, y) for y in sites[:5]] for x in sites])
        p, n = sc.contrasts(d)
        for q in (-3 * p, 1.5 * n):
            np.testing.assert_allclose(sc.recover(q), ric, atol=2e-13, rtol=0)


def test_extra_euclidean_coordinates_cannot_pass_both_signs():
    sites, _ = sc.blank(sc.source.read())
    sites = np.column_stack([sites, np.arange(len(sites)) ** 2 / 100])
    d = np.sum((sites[:, None] - sites[:5]) ** 2, axis=2)
    a, b = sc.contrasts(d)
    for k, (i, j) in enumerate(sc.PAIRS):
        w = sites[i] + sites[j]
        np.testing.assert_allclose(
            [a[k], b[k]],
            [np.sum((w - sites[k + 5]) ** 2), np.sum((w + 2 * sites[k + 11]) ** 2)],
            atol=1e-13,
            rtol=0,
        )
    assert min(b + 2 * a) > 0
