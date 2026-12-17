"""Independent early-support, calibration and orientation controls."""

import json
from fractions import Fraction as F
from math import pi, sqrt

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.metric import (
    readout as r,
)


def test_pinned_run():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())
    assert r.primary() == dict.fromkeys(range(4), F(1, 8))


def test_paths():
    # Exact reachable set under one list, including retention or exchange.
    def targets(site):
        s = {site}
        for i, j in r.EDGES:
            if s.intersection((i, j)):
                s.update([i, j])
        return s

    assert targets(4) == set(range(5))
    for i, t in enumerate([1, 2, 2, 3]):
        ways = {i: 1}
        for _ in range(t):
            assert not ways.get(4)
            for v, w in r.EDGES:
                ways[v] = ways[w] = ways.get(v, 0) + ways.get(w, 0)
        assert ways[4] == 1
    for source in range(4):
        for endpoint in (r.pilot.A, r.pilot.B, r.pilot.C, r.pilot.D):
            assert r.release(source)[endpoint, 0] > 0


def test_clock_floor():
    low = r.residual()
    for rho in np.linspace(1, 3, 201):
        s, t = sqrt(rho), sqrt(4 - rho)
        v = sqrt(9 - 2 * rho)
        assert (min(s, t) - 1) / (v - 1) <= (sqrt(2) - 1) / (sqrt(5) - 1) + 1e-14
        assert min(s, t) <= sqrt(2) + 1e-14
        x = (rho - 5) / 4
        z = (rho - 2) / 2
        gram = np.array([[1, x, 0.5], [x, 1, z], [0.5, z, 1]])
        assert abs(np.linalg.det(gram) - 3 * (rho - 1) * (3 - rho) / 16) < 1e-14
    assert 0.16 < low[0]["floor"] < 0.17
    assert 0.24 < low[1]["floor"] < 0.25
    assert abs(low[1]["offset"]) < 1e-12


def test_requested_scale_control():
    # Unit transfer calibration fixes the round scale. Half an angular arc
    # at pi/2 then reaches pi/4 beyond the pi/6 inscribed ball.
    assert 2 * sqrt(2) / pi < 3 / pi
    c = r.unfolding()
    assert set(map(tuple, c["plus_channel_x200"])) == {
        (36, 36),
        (36, 64),
        (64, 36),
        (64, 64),
    }
    # Tracing distinguishable transcripts removes the two free signs.
    for z in np.array(c["points_x10"]) / 10:
        tags = np.diag(z)
        assert np.allclose(tags @ tags.T, np.diag([0.49, 0.49, 0.01, 0.01]))


def test_metric_refinement():
    # Rational distributions on the exterior path split into equal public cells.
    for counts in ([1, 1, 1, 1], [49, 49, 1, 1], [3, 2, 9, 6]):
        n = sum(counts)
        v = [F(3, 2), F(-1, 2), F(-1, 3), F(-2, 3)]
        assert sum(v) == 0
        uniform = [a / k for a, k in zip(v, counts, strict=True) for _ in range(k)]
        assert n * sum(x * x for x in uniform) == sum(
            a * a * n / k for a, k in zip(v, counts, strict=True)
        )
