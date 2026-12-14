"""Independent impulse, clock-chain, source, and alternative travel checks."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
import json
from math import acos, ceil, sin, sqrt

import numpy as np

from . import direct_marks as d

SAVED = json.loads(d.OUT.read_bytes())


def test_observers_receive_the_marks():
    result = d.run()
    assert result["source"] == SAVED["source"]
    assert (
        result["flux_pair_sha256"]
        == SAVED["flux_pair_sha256"]
        == sha256(d.f.OUT.read_bytes()).hexdigest()
    )
    assert SAVED["arms"] == 64 and len(d.LABELS) == 56
    np.testing.assert_array_equal(d.SIGNS.sum(axis=1), 0)
    np.testing.assert_array_equal(d.SIGNS @ d.SIGNS.T, 64 * np.eye(56))
    for name in ("near", "far"):
        bank = result["groups"][name]
        assert bank == SAVED["groups"][name]
        faces = bank["faces"]
        assert len(set(bank["owners"])) == 4
        assert {(r["sender"], r["receiver"]) for r in bank["tags"]} == set(
            permutations(faces, 2)
        )
        for r in bank["tags"]:
            a, b = map(faces.index, (r["sender"], r["receiver"]))
            assert r["first"] == (6 if abs(a - b) == 2 else 3)
            assert r["contrast"] > d.THRESHOLD + 1e-6
    assert result["gravitational_curvature"] is result["calibrated_flight_time"] is None


def test_exact_single_pulse_without_a_code():
    # A positive path coefficient through t edges is the potential-to-flux
    # transfer divided by every intermediate face area and by 3^(2t-1).
    chart, *_ = d.b.fc.echo.sphere_input.build(False)
    graph = d.b.fc.graph(chart, 1)
    for bank in SAVED["groups"].values():
        for i in bank["faces"]:
            reached = {i}
            leading = {i: F(1)}
            for t in range(1, 7):
                arrivals = {}
                for u, w in leading.items():
                    for v, k in graph[u].items():
                        if v not in reached:
                            arrivals[v] = arrivals.get(v, F(0)) + w * k / 3
                for row in bank["tags"]:
                    if row["sender"] != i:
                        continue
                    if row["first"] == t:
                        assert (
                            abs(float(arrivals[row["receiver"]]) - row["contrast"])
                            < 1e-13
                        )
                    if row["first"] > t:
                        assert row["receiver"] not in arrivals
                leading = {v: amp / (3 * chart.areas[v]) for v, amp in arrivals.items()}
                reached.update(leading)


def test_clock_bound_and_coverage():
    assert SAVED["launches_per_sender"] == d.STARTS
    # For each incidence, start and end at the same observer as required.
    for stride, count in ((3, 10), (5, 6)):
        assert set(range(0, 30, stride)) <= set(d.STARTS)
        assert stride * count == 30 and count % 2 == 0
    for err, excluded in [(F(8194, 100000), True), (F(8195, 100000), False)]:
        assert ((5 * (1 - err)) ** 2 > 2 * (3 * (1 + err)) ** 2) == excluded
    # A uniform bound if neither spherical diagonal exceeds 1.95 rad.
    assert (sin(0.975) / 0.975) ** 2 > 2 * (3 / 5) ** 2
    assert (sin(0.6 * 1.198) / sin(1.198)) ** 2 < 0.5


def test_two_explanations_without_gravity():
    # Shortest arcs on a sphere, equal rates, no delays. Compare to a
    # nondirect square circuit and to unrestricted straight travel.
    for diagonal in (False, True):
        r, z = 1.8, 0.05
        length = r * acos(2 * z * z - 1 if diagonal else z * z)
        c = 6 if diagonal else 3
        assert ceil(length) == c
        assert ceil(2.7 * (2 if diagonal else 1)) == c
        assert ceil(2.7 * (sqrt(2) if diagonal else 1)) == (4 if diagonal else 3)


def test_cap_tomography_with_independent_modal_evolution():
    record = SAVED["source_measurement"]
    src, g, *_ = d.b.cap_mix.chart_data()
    assert SAVED["source"] == src
    z, _ = d.f.pulses(g)
    omega = g["omega"]
    phase = 1 - g["eigenvalues"] / 18 + 1j * omega / 3
    modes = g["axes"][36] * sqrt(g["area"][36]) * np.sqrt(omega)
    p = np.split(z, 2)[1]
    # The oscillator's real component is the centred flux. The tag
    # receiver reads raw flux, adding back C^T C q / 6 at that stop.
    raw = 1 - 1j * g["eigenvalues"] / (6 * omega)
    taps = np.array(
        [modes @ ((raw * phase**n).real[:, None] * p) for n in record["counts"]]
    )
    np.testing.assert_allclose(taps, record["unit_flux_readings"], rtol=0, atol=2e-13)
    cap = json.loads(d.f.OUT.read_bytes())["caps"][1]
    assert len(cap["faces"]) == 8
    weights = np.array(record["weights"])
    error = abs(weights) @ (1e-5 + 4e-7 * abs(taps).sum(axis=1) + 4e-14)
    assert abs(error - record["slope_error_bound"]) < 1e-13 and error < 0.00736
    live = d.run()["source_measurement"]
    for name, (prob, amp) in d.f.TRIALS.items():
        t = record["trials"][name]
        moments = [1, amp**2, amp * (2 * prob - 1)]
        covariance = np.array([[1, moments[-1]], [moments[-1], moments[1]]])
        np.testing.assert_allclose(
            np.diag(taps @ covariance @ taps.T), t["excess_squares"], rtol=0, atol=1e-13
        )
        np.testing.assert_allclose(moments, t["inferred_moments"], rtol=0, atol=1e-10)
        assert abs(weights @ t["excess_squares"] - cap["predicted"][name]) < 3e-10
        assert abs(live["trials"][name]["entropy_slope"] - t["entropy_slope"]) < 1e-10
    assert cap["predicted"]["same"] - cap["predicted"]["opposite"] - 2 * error > 0.0456
