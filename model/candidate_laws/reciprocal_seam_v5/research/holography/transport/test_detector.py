"""Check the exact native steering experiment and the separate supplied phase test."""

import json

import numpy as np
from flint import arb, arb_mat, ctx

from . import detector, registration as reg, replay, steering


def test_native_response():
    data = reg.experiment()
    receipt = json.loads(replay.RECEIPT.read_bytes())
    assert receipt["marks"] == [list(pair) for pair in reg.MARKS]
    panels = []
    for row in receipt["output"]:
        steering.check_readings(data[row["name"]]["edges"], row, reg.MARKS)
        panels.append(row["readings"])
    # A true rate is within 6e-11 of the stored decimal. Each entry is
    # a difference of two rates. Include roundoff in the float subtraction.
    with ctx.workprec(128):
        m = arb_mat([[arb(str(x), "1.21e-10") for x in line] for line in detector.matrix(panels)])
        assert abs(m.det()) > 0
        goal = arb_mat([[int(i == j) - arb(1) / 5 for j in range(5)]
                        for panel in panels for i in range(len(panel[0]) - 1)])
        solution = m.solve(goal).tolist()
        solution.append([-sum(column) for column in zip(*solution, strict=True)])
        assert sum(sum(x * x for x in row).sqrt() for row in solution) < 333
    panels = [np.array(p) / np.sum(p, axis=1, keepdims=True) for p in panels]
    base, weights = detector.fit(panels)
    assert np.all(base > np.linalg.norm(weights, axis=1))
    for panel in panels:
        expected = np.pad(np.eye(5) - 0.2, ((0, len(panel[0]) - 5), (0, 0)))
        np.testing.assert_allclose(np.array(panel).T @ weights, expected * detector.RADIUS,
                                   rtol=0, atol=1e-14)
    # If each run already carries the complete intervening positions, copying
    # one answer adds no distinction. All setting differences vanish.
    recorded = [[p[0]] * len(p) for p in panels]
    assert not detector.matrix(recorded).any()


def test_calibration_and_held_pairs():
    receipt = json.loads(replay.RECEIPT.read_bytes())
    observed = json.loads(detector.COUNTS.read_bytes())
    assert observed == detector.sample(receipt)
    report = detector.score(receipt, observed)
    assert report["questions"] == 1512
    assert report["largest_error"] < 4.1e-7
    assert report["smallest_bound"] > 0.00019
    assert report["inverse_norm"] < 116
    assert 116 * 29 * 2 * detector.ERROR < 0.01
    panels = [np.array(x) / detector.COPIES for x in observed["training"]]
    fit = detector.fit(panels)
    for j in (0, 7):
        target = detector.profiles(receipt["views"][j], receipt["probes"])
        settings = detector.policies(fit, target)
        assert np.min(settings) > 0
        np.testing.assert_allclose(settings.sum(axis=-1), 1.0, rtol=0, atol=1e-13)
        for k in range(7):
            shifted = detector.profiles(receipt["views"][j + k], receipt["probes"])
            np.testing.assert_allclose(shifted, target, rtol=0, atol=1e-11)


def test_separate_phase_apparatus():
    data = reg.experiment()
    receipt = json.loads(replay.RECEIPT.read_bytes())
    assert receipt["probes"] == [[1, 2, -1], [-2, 1, 1], [1, 1, 3]]
    distinct = {}
    for entry in receipt["output"]:
        n = len(entry["word"])
        pulses = entry["impulses"]
        local, marked = (np.array(pulses[key]) for key in ("local", "marked"))
        response = (local[:, 1] - local[:, 0]).T / 2
        distinct[tuple(entry["word"])] = response
        assert np.max(abs(marked - marked[0, 0])) < 2e-10
        for j, pair in zip((0, 7), pulses["gradients"], strict=True):
            pts = np.array(receipt["views"][j][:n])
            profile = pts @ np.array(receipt["probes"]).T / 256
            odd = (np.array(pair)[:, 1] - np.array(pair)[:, 0]).T / 2
            error = abs(odd - response @ profile)
            assert (error < np.ptp(profile, axis=0) ** 3 / 6 + 2e-10).all()
            assert error.max() < 2e-6
            assert np.linalg.svd(pts.T @ odd, compute_uv=False)[-1] > 3e-5
            assert abs(pts.T @ (response - response.T) @ pts).max() > 0.1

    def verify(word, name, matrix, minors):
        if name == "distinct":
            np.testing.assert_allclose(np.array(matrix.tolist(), float), distinct[word],
                                       atol=6e-11, rtol=0)
        if name == "antisymmetric":
            assert any(m < 0 for m in minors)
        else:
            assert all(m > 0 for m in minors)

    openings, _ = reg.enumerate_openings(data, data["path"])
    steering.certify(data["path"]["edges"], openings, verify)
