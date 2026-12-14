"""Independent shortest paths and second-order flux recurrence for the phase pilots."""

from fractions import Fraction as F
import json
from math import asin, ceil, sqrt

import networkx as nx
import numpy as np
from scipy.linalg import eigh

from . import marked_clock as m
from ...runner import check

REC = json.loads(m.OUT.read_bytes())


def test_source_and_orthogonal_arms():
    check(m.run(), REC)
    patterns = np.vstack([np.ones(64), m.d.SIGNS, m.PROBES])
    np.testing.assert_array_equal(patterns @ patterns.T, 64 * np.eye(61))
    native = REC["native"]
    old = json.loads(m.d.OUT.read_bytes())["source_measurement"]["trials"]
    np.testing.assert_allclose(
        native["excess_square_23"],
        [old[s]["excess_squares"][0] for s in ("same", "opposite")],
        atol=1e-11,
        rtol=0,
    )
    same, opposite = native["excess_square_23"]
    assert same - opposite - 2e-5 > 0.1746
    assert REC["proper_clock_ratio"] is None and REC["physical_bearing"] is None


def test_first_front_and_delay_control():
    b = m.d.b
    chart, *_ = b.fc.echo.sphere_input.build(False)
    graph = nx.Graph()
    for i, row in enumerate(b.fc.graph(chart, F(1))):
        for j, k in row.items():
            graph.add_edge(i, j, w=k)
    assert graph[30][32]["w"] == 2
    for trial in ("native", "control"):
        if trial == "control":
            graph.remove_edge(30, 32)
        for row in REC[trial]["arrivals"]:
            for f, t, x in zip(m.RIM, row["first"], row["signed"], strict=True):
                d, a = b.leading(graph, chart.areas, row["sender"], f)
                assert t == d and abs(float(a) - x) < 1e-12 and x > 0.0007
    assert [r["first"] for r in REC["native"]["arrivals"]] == [[4, 3, 3], [2, 3, 3]]
    # One point with fixed local channel latencies can reproduce the changed bins.
    for reading, flight in zip(REC["control"]["arrivals"], [2.75, 2.25], strict=True):
        assert reading["first"] == [ceil(flight + lag) for lag in (0.5, 0, 0)]


def test_two_modes_without_sign_codes():
    _, g, *_ = m.d.b.cap_mix.chart_data()
    curl = g["curl"]
    L = curl.T @ curl
    area = g["area"]
    lam, v = eigh(L, np.diag(area))
    assert np.min(np.diff(lam)) > 0.001
    w = np.arccos(1 - lam[m.MODES] / 18)
    np.testing.assert_allclose(w, REC["phase_per_record"], atol=1e-12, rtol=0)
    raw = area[:, None] * v[:, m.MODES]
    raw *= np.sign(raw[36])
    # Recover potential by inverting the unperturbed first flux update.
    q = np.linalg.solve(L + np.outer(area, area), 3 * raw * (1 - np.exp(1j * w)))
    for name in ("native", "control"):
        lap = L if name == "native" else L - curl[m.CUT].T @ curl[m.CUT]
        previous = raw
        current = raw - lap @ q / 3
        for _ in range(3):
            current, previous = (
                2 * current - previous - lap @ (current / area[:, None]) / 9,
                current,
            )
        r = REC[name]
        residual = np.angle(current[m.CLOCK] / raw[m.CLOCK] * np.exp(-4j * w))
        np.testing.assert_allclose(
            raw[m.CLOCK], r["signed_amplitudes"], atol=2e-10, rtol=0
        )
        np.testing.assert_allclose(residual, r["phase_residual_4"], atol=2e-10, rtol=0)
        assert r["min_radius_0_to_4"] > 0.1 and r["max_residual_step_0_to_4"] < 0.06
    angle = asin(sqrt(2) * 1e-6 / 0.1)
    assert 2 * angle < 0.000029
    assert max(w) + 0.06 + 2 * angle < 1.07
    x, y = REC["control"]["apparent_count_change_4"][2]
    assert abs(x - y) - 4 * angle / min(w) > 0.0329
