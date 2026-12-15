"""Test the launch exchange sign with the actual terminal marker-location reader."""

from itertools import combinations_with_replacement
import json

import numpy as np
import pytest

from . import source_sign as s


def direct(tag, j):
    """Propagate the six uniform even and three uniform odd directions separately."""
    m = s.a.sm.m
    launches = np.array(
        [
            m.feature(m.CENTRE + s.a.c.STEP * v) @ m.settings()
            for v in np.vstack((s.a.c.SETTINGS, s.a.c.HELD))
        ]
    )
    launches /= np.linalg.norm(launches, axis=1, keepdims=True)
    result = np.zeros((2, len(launches), 9))
    for g, h in combinations_with_replacement((1, 2, 3), 2):
        guide = m.chart(g, h, tag, j)
        left, where = m.starts(guide, tag, g, h)
        right = m.starts(guide, tag, h, g)[0]
        for index, sign in enumerate((1, -1)):
            if g == h and index == 1:
                continue
            y = (left + sign * right) @ launches.T / (2 if g == h else np.sqrt(2))
            for cut in range(1, 12):
                y = m.evolve_step(guide, guide.layers[cut % 5], y)
            for i in range(9):
                result[index, :, i] += (abs(y[where == i]) ** 2).sum(axis=0) / (
                    6 if index == 0 else 3
                )
    return result


def test_sign_is_measurable_and_predicts_both_sets():
    saved = json.loads(s.OUT.read_bytes())
    assert saved["manifest_sha256"] == s.a.sm.m.reg.DIGEST
    for panel, ((tag, j), forms) in zip(saved["panels"], s.a.observed(), strict=True):
        trials = direct(tag, j)
        np.testing.assert_allclose(
            trials[:, 0] * np.array([[2 / 3], [1 / 3]]),
            panel["joint"],
            atol=1.0e-13,
            rtol=0,
        )
        for index, x in enumerate(np.vstack((s.a.c.SETTINGS, s.a.c.HELD))):
            v = s.a.sm.m.feature(x)
            sign = np.array([v @ f @ v for f in s.components(forms)])
            sign /= sign.sum(axis=1, keepdims=True)
            np.testing.assert_allclose(sign, trials[:, index], atol=2e-12, rtol=0)
            for t in (-1 / 12, 0, 1 / 12):
                p = 1 / 3 + 2 * t
                # The same-name label is a random thinning of an even answer.
                recorded = (1 - p) * sign[0] + p * sign[1]
                distinct = p * (sign[0] + sign[1])
                if p == 0.5:
                    with pytest.raises(ValueError, match="both outcomes"):
                        s.readings(forms, t, s.LOTTERY, x=x)
                    np.testing.assert_allclose(recorded, distinct)
                    continue
                np.testing.assert_allclose(
                    recorded * s.readings(forms, t, s.LOTTERY, x=x)[3],
                    distinct,
                    atol=1e-13,
                    rtol=0,
                )


def test_conditional_metric_and_coarsening():
    for _, forms in s.a.observed():
        for t in (-0.04, 0, 0.04):
            diff = []
            for q0, b in (s.SIGN, s.LOTTERY):
                q = q0 + b * t
                yes, no = s.components(forms, (q0, b))[::-1]
                score = s.a.sm.m.metric(q * yes + (1 - q) * no, x=s.a.ZERO)[1]
                full = (
                    q * s.a.sm.m.metric(yes, x=s.a.ZERO)[1]
                    + (1 - q) * s.a.sm.m.metric(no, x=s.a.ZERO)[1]
                )
                supplied = s.a.sm.metric(s.readings(forms, t, (q0, b)))
                np.testing.assert_allclose(
                    full - score, supplied * q0 * (1 - q0) / b**2, atol=2e-16, rtol=1e-8
                )
                diff.append(full - score)
            assert np.linalg.eigvalsh(diff[0] - diff[1]).min() > 0


def test_central_and_adjusted_scales():
    for panel, (_, forms) in zip(
        json.loads(s.OUT.read_bytes())["panels"], s.a.observed(), strict=True
    ):
        for name, question, change in [("sign", s.SIGN, 3), ("lottery", s.LOTTERY, -6)]:
            actual = s.surface(forms, question)
            assert actual == pytest.approx(panel[name], rel=1.0e-7)
            assert actual["adjusted_slope"] == pytest.approx(
                actual["centre_slope"] + change * actual["scalar"], rel=1e-7
            )
            for adjust in (False, True):

                def value(t):
                    return s.a.sm.curvature(s.readings(forms, t, question, adjust))

                eps = 1.0e-5
                slope = (value(eps) - value(-eps)) / (2 * eps)
                assert slope == pytest.approx(
                    actual["adjusted_slope" if adjust else "centre_slope"], abs=0.02
                )
        assert panel["sign"]["centre_slope"] * panel["lottery"]["centre_slope"] < 0
        assert min(panel[key]["adjusted_slope"] for key in ("sign", "lottery")) > 100
