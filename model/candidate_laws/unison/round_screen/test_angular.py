"""Graph symmetry, intervention control and single-journal replay."""

import json

import numpy as np

from . import angular


def test_projector_and_off_axis_pulse():
    log = angular.receive.load(1804)[0]
    faces = log["faces"]
    site = faces[0][0]
    _, (_, modes, B), _ = angular.system(faces)
    perm = angular.rotation(faces, site)
    Q = angular.complement(perm)
    eye = np.eye(len(perm))
    power = np.arange(len(perm))
    average = np.zeros_like(eye)
    for _ in range(5):
        average += eye[power] / 5
        power = perm[power]
    np.testing.assert_allclose(Q @ Q.T, eye - average, atol=1e-14)
    np.testing.assert_allclose(Q.T @ Q, np.eye(Q.shape[1]), atol=1e-14)
    K = B.T @ B
    # Evolve a unit impulse with the full matrix. Check every retained direction.
    x, p = np.zeros(len(perm)), eye[site].copy()
    for _ in range(32):
        p -= K @ x / 6
        x += p / 3
        p -= K @ x / 6
        np.testing.assert_allclose(x @ modes, 0, atol=1e-12)
        np.testing.assert_allclose(p @ modes, 0, atol=1e-12)
    assert np.linalg.norm(eye[faces[0][1]] @ modes) > 0.01


def test_single_settlement_replay():
    data = json.loads(angular.OUTPUT.read_text())
    raw = json.loads(angular.OUTPUT.with_name("field.json").read_text())["raw"]
    assert [case["seed"] for case in data] == [1804, 2804, 3804]
    for case in data:
        run = angular.assess(case["seed"])
        original = next(row for row in raw if row["seed"] == case["seed"])
        assert run["receipts"] == case["receipts"] == original["receipts"]
        assert run["pulse_projection"] == 0
        assert run["checks"]["fixed"] == [0, 3] and run["checks"]["rings"] == 128
        for row, prior in zip(run["rows"], case["rows"], strict=True):
            assert row["modes"] == row["degree"] * (row["degree"] + 1)
            assert (
                row["reports"] == prior["reports"] == 3 * row["modes"] * row["passes"]
            )
            for name in ("cylinder", "no_curvature", "frozen"):
                for key in ("kl", "log_ratio", "tv_upper"):
                    np.testing.assert_allclose(
                        row[name][key], prior[name][key], atol=1e-8
                    )
