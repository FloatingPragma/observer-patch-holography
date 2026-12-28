"""Cross-check the chart argument by alternating paths and actual optical lengths."""
import json
from pathlib import Path

import numpy as np
import pytest

from . import comoving, embedding, incidence


CHARTS = [json.loads(row)["chart"] for row in
          Path(__file__).with_name("results.jsonl").read_text().splitlines()]


@pytest.mark.parametrize("chart", CHARTS, ids=["twenty", "eighty"])
def test_deadlines(chart):
    n = len(chart)
    L, flat, sphere, hyper = {20: (5, 3, 5, 4), 80: (11, 6, 9, 9)}[n]
    expected = dict(homes=n, recorded=L, flat=flat, round=sphere,
                    hyperbolic_upper=hyper)
    assert comoving.bounds(chart) == expected
    assert comoving.bounds([[n-1-i for i in row[::-1]] for row in chart[::-1]]) == expected
    logs, other = incidence.antipodes(chart)
    x, _ = embedding.coordinates(chart)
    unit = x/np.linalg.norm(x, axis=1)[:, None]
    angle = np.arccos(np.clip(unit@unit.T, -1, 1))
    direct = np.linalg.norm(x[:, None] - x, axis=2)
    for metric, last in ((direct, flat), (angle, sphere)):
        tick = metric[np.arange(n)[:, None], chart].max()
        far = metric[np.arange(n), other]
        assert np.all((last-1)*tick < far) and np.all(far < last*tick)
    # Count early cone entries by lag over every ordered pair.
    extra = np.zeros(L+1, dtype=int)
    for i, log in enumerate(logs):
        for d, group in enumerate(log):
            for j in group:
                for k in range(L+1):
                    inside = angle[i, j] <= (k+1e-6)*tick
                    if k >= d:
                        assert inside
                    elif inside:
                        extra[k] += 1
    assert extra.tolist() == ([0]*6 if n == 20 else
                              [0, 0, 0, 0, 360, 660, 840, 660, 720, 320, 80, 0])


def ratio(distances, chart, other):
    """Four walks alternate across two opposite edges in every window."""
    far = distances[np.arange(len(chart)), other]
    return min((far[i]+far[j])/(distances[i, j]+distances[other[i], other[j]])
               for i, row in enumerate(chart) for j in row)


@pytest.mark.parametrize("chart", CHARTS, ids=["twenty", "eighty"])
def test_unequal_pairs(chart):
    # These are controls on the inequality, not synthetic journals.
    _, other = incidence.antipodes(chart)
    x, _ = embedding.coordinates(chart)
    radius = np.linalg.norm(x[0])
    theta = 2*np.arcsin(1/(2*radius))
    limits = comoving.bounds(chart)
    rng = np.random.default_rng(411)
    for noise in (0, 0.0001, 0.2, 2):
        sample = x+noise*rng.normal(size=x.shape)
        norm = np.linalg.norm(sample, axis=1)
        unit = sample/norm[:, None]
        direct = np.linalg.norm(sample[:, None]-sample, axis=2)
        angle = np.arccos(np.clip(unit@unit.T, -1, 1))
        z = np.hypot(1, norm)
        hyper = np.arccosh(np.maximum(1, np.outer(z, z) - sample@sample.T))
        a = ratio(direct, chart, other)
        b = ratio(angle, chart, other)
        assert a <= 2*radius+1e-9 and b <= np.pi/theta+1e-7
        assert np.allclose([a, b], [2*radius, np.pi/theta]) == (not noise)
        assert ratio(hyper, chart, other) < limits["hyperbolic_upper"]
