"""Source and count checks independent of the executable summary."""

import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return import (
    instrument as meter,
)
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.__main__ import (
    light_clock,
)


def test_full_tomography_recovers_the_cross_term_with_arbitrary_initial_phase():
    rng = np.random.default_rng(63378)
    raw = rng.normal(size=3) + 1j * rng.normal(size=3)
    raw /= np.linalg.norm(raw)
    axis = Rotation.from_rotvec([0.3, -0.6, 0.2]).as_matrix()
    h = axis[:, 2]
    c = (axis[:, 0] + 1j * axis[:, 1]) / math.sqrt(2)
    returned = raw[:, None] @ raw.conj()[None, :]
    keep = 0.7
    signed, radius = meter.coherence(meter.cartesian(returned, rng, keep=keep), h, c)
    assert abs(signed - 2 * keep * np.vdot(h, returned @ c)) <= radius
    np.testing.assert_allclose(h.conj() @ np.outer(c, c.conj()) @ c, 0, atol=1e-14)


def test_optical_mass_redecodes_both_incident_energies_and_signs_from_counts():
    _, optical, scans, _ = meter.loaded_source()
    for i, lab in enumerate(optical["labs"]):
        for p in ("1", "2", "4", "10"):
            for key, prior in lab["ports"][p]["optical"].items():
                if key.startswith(("moving/", "retarder/", "parked/")):
                    fresh = meter.recoil(scans[i][p][key], prior)
                    np.testing.assert_allclose(
                        fresh["energy_transfer"],
                        prior["energy_transfer"][1:],
                        atol=2e-11,
                    )
                    if "finite_mass" in prior:
                        np.testing.assert_allclose(
                            fresh["finite_mass"], prior["finite_mass"][1:], atol=2e-11
                        )


def test_formation_replay_and_rotations_on_the_same_source_match_the_direct_phase():
    excerpt, optical, _, _ = meter.loaded_source()
    for p in meter.mass.PORTS:
        u, raw, v, coin, _ = meter.source(excerpt, p, optical["contrast"])
        keep = abs(np.vdot(v[:, 1], raw)) ** 2
        assert math.isclose(
            keep, optical["labs"][0]["ports"][str(p)]["source_admission"]
        )
        assert abs(keep - abs(np.vdot(v[:, 2], raw)) ** 2) < 1e-13
        a, c = v[:, 0], v[:, 1]
        initial = np.vdot(a, raw) * np.vdot(c, raw).conjugate()
        n = 113
        out = np.linalg.matrix_power(u, n) @ raw
        z = np.vdot(a, out) * np.vdot(c, out).conjugate()
        np.testing.assert_allclose(z / initial, np.conj(coin[0, 0]) ** n, atol=5e-13)
        np.testing.assert_allclose(
            meter.rest.returning_wave(coin, 0, True),
            meter.rest.returning_wave(coin, 0.42, False),
            atol=1e-14,
        )


def test_all_held_predictions_changed_controls_and_completed_echoes():
    stored = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in stored["labs"]:
        for p in ("1", "2", "4", "10"):
            row = lab["ports"][p]
            assert len(row["held_phase_residual_98"]) == 2
            assert all(
                lo <= 0 <= hi for lo, hi in row["held_phase_residual_98"].values()
            )
            assert (
                max(
                    v["visibility_99"][1]
                    for v in row["clock"]["positive_selected"]["stops"].values()
                )
                < 0.001
            )
            for modes in row["independent_momentum_clock"].values():
                plo, phi = modes["parked"]["transfer_per_radar_period_99"]
                assert (
                    plo <= 0 <= phi < modes["guided"]["transfer_per_radar_period_99"][0]
                )
        r = lab["ports"]["4"]
        assert (
            r["clock"]["retarder"]["rate_per_radar_period_99"][0]
            > r["mass_on_guide_99"][1] + 0.18
        )
        for stop in lab["opposite_light_clock"]:
            assert all(sum(bank) == meter.SHOTS for bank in stop["address_counts"])
            if stop["words"] == 32:
                assert [np.argmax(bank) for bank in stop["address_counts"]] == [0, 64]
            if stop["words"] % 64 == 0:
                assert all(bank[32] == meter.SHOTS for bank in stop["address_counts"])
    fast = light_clock([1], np.random.default_rng(617))[-1]
    slow = light_clock([0, 1], np.random.default_rng(617))[-1]
    assert fast["address_counts"] == slow["address_counts"]
    assert slow["offered_slots"] == 2 * fast["offered_slots"]
