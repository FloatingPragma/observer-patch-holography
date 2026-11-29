"""Checks using the literal delayed reference instrument and the public count table."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.clock_standard.__main__ import (
    ARMS, SHOTS, SMALL, joint_law, matrix_from_counts, overlap, relative_angle,
)


def test_spin_pairs_match_a_delayed_bell_projection_and_reconstruct_the_turn():
    u = Rotation.from_rotvec([0.31, -0.18, 0.22]).as_matrix()
    initial = np.eye(3).ravel()/math.sqrt(3)
    ray = np.kron(np.eye(3), u) @ initial
    physical = joint_law(u)
    for i, j in np.ndindex(3, 3):
        for a, b in np.ndindex(3, 3):
            effect = np.kron(SMALL[i, a].T, SMALL[j, b])
            np.testing.assert_allclose(physical[i, j, a, b], np.vdot(ray, effect @ ray), atol=2e-15)
    np.testing.assert_allclose(physical.sum(axis=3), 1/3, atol=2e-15)
    rounded = np.rint(physical*SHOTS).astype(np.int64)
    for i, j in np.ndindex(3, 3):
        rounded[i, j, 1, 1] += SHOTS - rounded[i, j].sum()
    np.testing.assert_allclose(matrix_from_counts(rounded), u, atol=1e-8)


def test_relative_angle_survives_axis_changes_scalar_shifts_and_branch_endpoints():
    previous = Rotation.from_rotvec([0.4, 0.3, 0.01]).as_matrix()
    for angle in (0, 0.1729, 2.719, math.pi):
        step = Rotation.from_rotvec([angle, 0, 0]).as_matrix()
        lo, hi = relative_angle(step @ previous, previous)
        assert lo <= angle <= hi
    for edge in law.LABELLING:
        first, second = law.seam_kraus(edge, 0.83)
        assert np.isclose(np.linalg.norm(Rotation.from_matrix(first[:3, :3].real).as_rotvec())
                          / np.linalg.norm(Rotation.from_matrix(second[3:, 3:].real).as_rotvec()),
                          (3 + math.sqrt(5))/2)
    np.testing.assert_allclose(joint_law(previous), joint_law(np.exp(1.43j)*previous), atol=2e-15)


def test_both_labs_draw_every_bank_and_resolve_the_changed_controls():
    data = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in data["labs"]:
        for key, word in lab["words"].items():
            for prefix in word["spin_banks"]:
                assert set(prefix) == set(ARMS)
                for counts in prefix.values():
                    matrix_from_counts(counts)
            if key != "calibration":
                forecast = word["held_first_forecast_99"]
                reference = word["elapsed_99"]["reference"]
                assert all(overlap(forecast, word["elapsed_99"][k]) for k in ("first", "shifted"))
                assert not overlap(forecast, word["elapsed_99"]["half_speed"])
                assert overlap([t/2 for t in reference], word["bypass"]["shifted"]["phase_99"])
                assert not overlap(word["bypass"]["first"]["phase_99"], word["bypass"]["shifted"]["phase_99"])
