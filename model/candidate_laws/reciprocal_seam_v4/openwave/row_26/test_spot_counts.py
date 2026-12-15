"""Launch calibration, a square interpolation and a separate local bearing."""

import json
import numpy as np
import pytest

from . import spot_counts as c
from . import spot_metric as m


def test_pilot_uses_all_launches_and_no_detected_only_normalization():
    points = m.stations()[m.INDEX]
    np.testing.assert_allclose(
        points[[0, 2, 4]] @ points[[0, 2, 4]].T, m.GS, atol=1e-15
    )
    np.testing.assert_allclose(points[3], points[2] - points[0])
    assert round(np.linalg.det(m.pilot() * 64)) == 2**15 * 13**6
    for v in np.vstack([c.SETTINGS, c.HELD]):
        x = m.CENTRE + c.STEP * v
        a = m.feature(x) @ m.settings()
        ref = m.neutral(1, 11)[2, 0].conjugate()
        for t in (1, 6):
            source = m.neutral(1, t)[:, m.INDEX] @ a
            sample = m.neutral(t, 11)[2]
            visible = sample @ source
            mask = 1 - 2 * np.eye(9)
            dark = (mask * sample) @ source
            weights = ref * (visible - dark[m.INDEX]) / 2
            assert ref * visible == pytest.approx(1)
            assert weights.real.sum() == pytest.approx(1)
            np.testing.assert_allclose(weights.real @ points, x, atol=3e-14)
            np.testing.assert_allclose(
                weights.real @ (points**2).sum(1), x @ x, atol=3e-14
            )
            assert weights.real.min() < 0
            assert np.linalg.norm(a) > 1


def test_design_and_terminal_tables():
    assert round(np.linalg.det([c.basis(x) for x in c.SETTINGS])) == 41472
    out = json.loads(c.OUT.read_bytes())
    for r, q in zip(c.report()["results"], out["results"], strict=True):
        for key in ("frequencies", "held"):
            np.testing.assert_allclose(r[key], q[key], atol=5e-13, rtol=0)
            np.testing.assert_allclose(np.sum(q[key], axis=-1), 1, atol=5e-13, rtol=0)
        assert r["max_held_error"] < 1e-13
        for view in ("full", "merged"):
            for key in q[view]:
                np.testing.assert_allclose(
                    r[view][key], q[view][key], atol=2e-7, rtol=5e-7
                )
        assert r["full"]["derivative"] < 0 < r["merged"]["derivative"]


def test_metric_change_under_blind_merger_and_minimal_outputs():
    forms = m.panels(5, 0, [16])[16]
    full, slope = forms
    diff = []
    for delta in (-0.04, 0, 0.01):
        a = full + delta * slope
        _, g, _ = m.metric(a)
        _, reduced, _ = m.metric(c.group(a))
        diff.append(g - reduced)
        # A full-rank chart into four bins fills an open piece of the radius-2 sphere.
        four = np.vstack((a[:3], a[3:].sum(0, keepdims=True)))
        _, small, r = m.metric(four)
        assert np.linalg.det(small) > 1e-8
        assert r == pytest.approx(1.5, abs=1e-7)
    np.testing.assert_allclose(diff[0], diff[2], atol=1e-11)
    assert np.linalg.matrix_rank(diff[0], tol=1e-9) == 1
