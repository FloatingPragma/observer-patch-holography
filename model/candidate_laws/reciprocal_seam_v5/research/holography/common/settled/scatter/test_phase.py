"""Independent response, branch and calibration checks on the eight-seat clock."""

import json
from math import pi

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.journey.test_readings import (
    assert_same,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scatter import (
    path,
    shells,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scatter import (
    phase as p,
)


def test_all_pulses_and_common_phase():
    # Count the common field once for the disjoint visit.
    direct = p.pulse(p.LINKS)
    serial = p.raw(p.LINKS)
    p.check(direct, serial * np.exp(3j * p.E))
    p.check(np.linalg.matrix_power(direct, 4), p.I * np.exp(-4j * p.E))
    # A single primitive gate can violate conservation. The whole move can't.
    trial = p.raw(path.visit(0, 2))
    assert np.linalg.norm(trial @ p.P - p.P @ trial) > 0.2
    joined = p.raw(path.move(0, 1))
    p.check(joined @ p.P, p.P @ joined)


def test_inference_from_chord():
    for weight in (0.005, 0.25, 0.5, 1.0):
        for phase in (0.3, pi / 2, pi, 3 * pi / 2, 6.0):
            c = 1 - weight + weight * np.exp(1j * phase)
            p.check(p.infer(c.real, c.imag), [weight, phase])


def test_all_subset_predictions():
    code = p.codes()[0]
    forward, adj = p.prepare_echo(p.word(code))
    amplitudes = np.array([[1, 0, 0, 0]], complex)
    for setting in code:
        shells.step(amplitudes, np.array([setting]))
    ref = abs(amplitudes[0]) ** 2
    for sel in range(1, 16):
        phi = sum(r for j, r in enumerate(ref) if sel & (1 << j))
        for m in range(5):
            pred = 1 - phi + phi * 1j**m
            x = p.readback((forward, adj), sel, 0, p.I[:, 0], m)
            p.check(p.signs(x), [pred.real, pred.imag])
            p.check(x[:, 2], (1 - abs(pred) ** 2) / 2)


def test_idle_and_forgetting_the_endpoint():
    w = p.prepare_echo(p.word(p.codes()[1]))
    for m in range(5):
        d = p.readback(w, 15, 0, p.I[:, 0], m)
        b = p.readback(w, 15, 1, p.I[:, 1], m)
        p.check(p.signs(d + b), 0)
        ac = p.readback(w, 15, 2, p.idle(3)[0], m)
        p.check(p.signs(ac), 0)
        p.check(p.detector(1, "X", p.returned(w, p.idle(3)[0], 15, m)), [1, 0, 0])


def test_pinned_replay():
    d = p.run()
    assert_same(d, json.loads((p.HERE / "phase.json").read_text()))
    assert d["phase_error"] < 0.0006
    assert d["radius_error"] < 0.00146
    limits = d["common_rate_required"]
    assert limits[0][1] < limits[2][0] < limits[2][1] < limits[1][0]
    for seq, item in zip(p.codes(), d["trials"], strict=True):
        a = np.array([[1, 0, 0, 0]], complex)
        for setting in seq:
            shells.step(a, np.array([setting]))
        p.check(shells.angular(a)[0], item["angles"]["expected"])
        assert all(r["leakage"] > 0 for r in item["single_links"])
        for row in item["single_links"] + item["angles"]["masks"]:
            assert abs(row["from_Y"] - row["work_in_k"]) <= d["component_error"]
            assert abs(row["from_Z"] - row["work_in_k"]) <= d["component_error"]
