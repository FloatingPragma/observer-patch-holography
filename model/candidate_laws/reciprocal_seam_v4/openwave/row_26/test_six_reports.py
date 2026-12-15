"""Test lossless position reporting without disclosing a source arm."""

import json

import numpy as np
import pytest

from . import six_reports as s
from . import source_metric as m
from . import source_arms as a


def test_receipt():
    data = s.report()
    expected = json.loads(s.OUT.read_bytes())
    for x, y in zip(data["cases"], expected["cases"], strict=True):
        assert x["nearest_pair"] == y["nearest_pair"]
        assert x["excluded_pairs"] == 30
        for key in (
            "scores",
            "source_information",
            "nominal_loss",
            "full",
            "six",
            "loss_comparison",
            "tangent",
        ):
            np.testing.assert_allclose(x[key], y[key], atol=2e-6, rtol=1e-7)
        np.testing.assert_allclose(x["full"], x["six"], atol=2e-6, rtol=1e-7)


def test_spatial_loss_and_unequal_refinement():
    k = s.channel().astype(float)
    # A fixed report may split a sensitive outcome or pool the four blind ones.
    split = np.vstack([k, 0.3 * k[2]])
    split[2] *= 0.7
    for _, forms in a.observed():
        for step in (0, 0.01, -0.025):
            data = (forms[0] + step * forms[1], forms[1])
            where = np.array([0.03, -0.2, 0.15])
            g = m.metric(m.records(data, x=where))
            for channel in (k, split):
                np.testing.assert_allclose(
                    m.scalar(s.pool(data, channel), x=where),
                    m.scalar(data, x=where),
                    rtol=2e-8,
                    atol=1e-6,
                )
            for v in np.vstack([np.eye(3), [1, -1, 1], [1, 2, 0]]):
                expect = v @ g @ v
                live = s.spatial_loss(data, where, v, 0.0001)
                assert live == pytest.approx(expect, rel=2e-7, abs=2e-12)


def test_silent_outcomes_and_one_false_merge():
    for _, forms in a.observed():
        p, b = forms[0][:, 0, 0], forms[1][:, 0, 0]
        q = s.channel(("AD", "BEF", "C", "G", "H", "I"))
        loss = np.sum(b * b / p) - np.sum((q @ b) ** 2 / (q @ p))
        assert loss / p.sum() > 0.02
        np.testing.assert_allclose(loss, s.pair_loss(p, b / p, 0, 3), rtol=1e-9)
        np.testing.assert_allclose(forms[1][[0, 1, 4, 5]], 0, atol=5e-10)


def test_intervals_catch_a_lost_source():
    panel = s.sb.read()["panels"][0]
    panel["frequencies"][1] = panel["frequencies"][0]
    with pytest.raises(AssertionError):
        s.certify(panel)
