"""Independent embedded-space geodesics, linearized motion and error scale."""

from itertools import combinations
import json

from flint import arb, ctx
import numpy as np
import pytest

from . import survey_controls as sc, tetra_ranges as tr


def test_all_velocity_directions_and_sectional_curvatures():
    g = np.eye(3) - (1 - np.eye(3)) / np.sqrt(5)
    for names in sc.PANELS:
        x, w = sc.sr.survey(names)
        p = x @ np.linalg.cholesky(g)
        i, j = np.triu_indices(len(x), 1)
        # The sum of the velocity coefficients at each site is zero.
        stress = np.zeros_like(p)
        np.add.at(stress, i, w[:, None] * (p[i] - p[j]))
        np.add.at(stress, j, w[:, None] * (p[j] - p[i]))
        np.testing.assert_allclose(stress, 0, atol=3e-13)
        # Every symmetric curvature operator is tested by its coefficients.
        b = np.cross(p[i], p[j])
        np.testing.assert_allclose(
            (b.T * w) @ b, np.linalg.det(g) * np.eye(3), atol=2e-13, rtol=0
        )


def test_independent_geodesic_embedding():
    # A chord and inverse half-angle instead of arccos near 1.
    with ctx.workprec(128):
        for names in sc.PANELS:
            x, _, _ = sc.panel(names)
            v = np.array([sc.TWICE[k] for k in names]) / 2
            axis = np.asarray(sc.AXIS) / np.sqrt(14)
            for mode, k, _ in sc.CASES:
                for h in (-0.002, 0.002):
                    p = 0.04 * (np.array(x, float) + h * v)
                    rate = k * h
                    along = np.zeros((7, 1))
                    if mode == "product":
                        along = p @ axis[:, None]
                        p -= along * axis
                    d = (
                        tr.surface(p * np.sqrt(abs(rate)), np.sign(rate)) / abs(rate)
                        if rate
                        else tr.chords(p)
                    )
                    d += tr.chords(along)
                    predicted = sc.distances(x, names, arb(".04"), arb(h), mode, k)
                    actual = [d[i, j] for i, j in combinations(range(7), 2)]
                    np.testing.assert_allclose(
                        np.array(predicted, float), actual, atol=3e-16, rtol=0
                    )


def test_step_control_and_error():
    record = sc.report()
    saved = json.loads(sc.OUT.read_bytes())
    assert record["manifest"] == saved["manifest"] and record["steps"] == saved["steps"]
    for names, panels in record["panels"].items():
        small, big = panels
        assert small["absolute_slope_gain"] == pytest.approx(
            16 * big["absolute_slope_gain"], rel=1e-12
        )
        for row, old in zip(panels, saved["panels"][names], strict=True):
            assert row["radius"] == old["radius"]
            assert row["absolute_slope_gain"] == pytest.approx(
                old["absolute_slope_gain"], rel=1e-12
            )
            for c, v in zip(row["controls"], old["controls"], strict=True):
                assert c["model"] == v["model"]
                np.testing.assert_allclose(
                    c["estimates"], v["estimates"], atol=1e-12, rtol=0
                )
                assert c["fine_error"] < 0.005201
                assert abs(c["extrapolated"] - c["scalar_rate"]) < 1.6e-9
