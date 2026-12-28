"""Cross the reference against a direct null space and unprojected powers."""
import json
from math import log
from pathlib import Path

import numpy as np
import pytest

from ...janus.fields.transit.erasure import contacts
from .detector import opposite, propagate
from .mixture import lower
from .panel import jobs
from .phase import modes
from .reference import compare, stationary


def test_fixed_projection_and_contrast():
    edge = opposite(contacts(80))
    numer, scale = stationary(edge)
    p = numer/scale
    eye = np.eye(240)
    u = propagate(eye, edge).T/3
    basis = np.linalg.svd(u-eye)[2][-42:]
    np.testing.assert_allclose(p, basis.T @ basis, atol=1e-12)
    q = sum(r/d for _, _, r, d in modes(edge))
    w = np.linalg.matrix_power(u, 4) @ q / 24
    h = w-(17/81)*p/42
    for t, predicted in ((0, 0), (4, 64/81), (8, 0)):
        power = np.linalg.matrix_power(u, t)
        assert np.sum(h*power) == pytest.approx(predicted, abs=1e-12)
        assert np.sum(p*power) == pytest.approx(42)

    x, b = np.random.default_rng(349).choice((-1, 1), size=(2, 67, 240))
    result = compare(edge, x, b)
    y = (b*(x @ h.T)).sum(axis=1)
    terms = [max(-1., .55*value) for value in y]
    expected = sum(log(1+z+z*z/2) for z in terms)
    expected -= len(y)*log(1+.55**2*1.8*np.sum(h*h)/2)
    assert result["log_product"] == pytest.approx(expected, abs=1e-6)
    assert result["contrast"] == pytest.approx(y.mean(), abs=1e-8)
    assert result["reference"] == pytest.approx(np.sum(b*(x @ p))/(len(y)*42), abs=1e-8)
    assert result["rotating"] == pytest.approx(np.sum(b*(x @ w.T))/len(y), abs=1e-8)


def test_reference_schedule():
    tasks = list(jobs(None, None, reference=True))
    assert [(level, mode, start, count) for _, _, level, mode, start, count in tasks] == [
        (1, "echo", i, 32) for i in range(54300000, 54301024, 32)]
    with pytest.raises(ValueError, match="80-home"):
        stationary(opposite(contacts(20)))
    with pytest.raises(ValueError, match="one sign"):
        compare(opposite(contacts(80)), np.ones((1, 240)), np.zeros((1, 240)))
    with pytest.raises(ValueError, match="nonfinite"):
        lower(np.array([np.nan]), .4, .1, .2)


def test_reserved_panels():
    row = json.loads(Path(__file__).with_name("reference.json").read_text())
    assert row["count"] == 1024
    assert [block["t"] for block in row["panels"]] == [0, 4, 8]
    for block in row["panels"]:
        expected = block["rotating"]-17/81*block["reference"]
        assert block["contrast"] == pytest.approx(expected, abs=2e-8)
        assert (block["log_product"] > log(100)) == (block["t"] == 4)
