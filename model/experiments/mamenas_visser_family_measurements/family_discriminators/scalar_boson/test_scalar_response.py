"""Regression checks against the recorded joint signs and independent operator identities."""

import json

import numpy as np
from scipy.linalg import expm

from . import __main__ as study


def record():
    return json.loads((study.HERE / "results.json").read_bytes())


def covers(interval, quantity):
    return interval[0] <= quantity <= interval[1]


def test_measured_source_tags_survive_unequal_real_local_frames():
    rng = np.random.default_rng(97)
    frame = {}
    for p in study.PORTS:
        a = rng.normal(size=(3, 3))
        frame[p] = expm(a - a.T)
    for branch in (0, 1):
        for time in (1, 7, 32):
            pair = np.kron(
                np.linalg.matrix_power(frame[1], time),
                np.linalg.matrix_power(frame[2], time),
            )
            coefficients = (pair @ study.SCALAR[:, branch]).reshape(3, 3)
            np.testing.assert_allclose(
                coefficients @ coefficients.conj().T, np.eye(3) / 3, atol=1e-12
            )
            np.testing.assert_allclose(
                coefficients.T @ coefficients.conj(), np.eye(3) / 3, atol=1e-12
            )
            np.testing.assert_allclose(
                study.observed_tag_probabilities(frame, time, branch),
                np.eye(2)[branch],
                atol=1e-12,
            )
    np.testing.assert_allclose(
        study.SCALAR.conj().T @ study.SCALAR, np.eye(2), atol=1e-12
    )


def test_detector_reconstructs_archive_and_independent_prebooked_words():
    r = record()
    archive = json.loads(study.sphere.EXCERPT.read_bytes())
    assert r["source_sha256"] == study.sha(study.sphere.EXCERPT)
    assert r["protocol_sha256"] == study.sha(study.HERE / "PROTOCOL.md")
    sectors = study.sphere.first_word(archive) + [
        p["peer_sector"] for p in archive["peers"]
    ]
    tape = study.sphere.steps(archive)
    frozen = [np.sqrt(2) if mark < 0 else 0 for _, _, _, mark in tape]
    assert len(tape) == 84
    for lab in r["labs"]:
        book = lab["live_booking"]
        observed = []
        for yes_aa, yes_bb, yes_ab in book["plus_AA_BB_AB"]:
            observed.append(
                np.sqrt(
                    np.clip(
                        2 * (yes_aa + yes_bb - 2 * yes_ab) / r["booking_shots"], 0, 2
                    )
                )
            )
        np.testing.assert_allclose(
            observed, book["published_contrasts"], atol=0, rtol=0
        )
        assert book["maximum_marginal_drift"] < 1e-12
        for mode, settings in (("native", frozen), ("live", observed)):
            # Recompose the candidate Kraus blocks without calling the multi-port replay.
            for p in (4, 10):
                rotation = np.eye(3, dtype=complex)
                for (a, b, edge, _), s in zip(tape, settings, strict=True):
                    if p in (a, b):
                        rotation = (
                            study.rest.turn(tuple(edge), float(s), sectors[p])
                            @ rotation
                        )
                angle = np.arccos(np.clip((np.trace(rotation).real - 1) / 2, -1, 1))
                for tag in ("low", "high"):
                    assert covers(
                        lab["arms"][mode]["lines"][tag][f"port{p}"]["per_nominal_word"],
                        angle,
                    )


def test_all_joint_starts_refusals_and_held_lines():
    r = record()
    checked = 0
    for lab in r["labs"]:
        assert int(np.sum(lab["clock_bits"][: lab["opportunities"]["32"]])) == 32
        for arm in lab["arms"].values():
            for setting in arm["source_analyzer"].values():
                for tag, offset in (("low", 1), ("high", 2), ("coherent_plus", 1)):
                    row = setting[tag]
                    assert sum(row) == study.STARTS and row[0] > 0
                    assert row[offset] == sum(row[1:]) > 0
            for cut in arm["joint_counts"].values():
                for field, rows in cut.items():
                    assert len(rows) == (1 if field in study.NATIVE else 2)
                    for row in rows:
                        assert len(row) == 5 and sum(row) == study.STARTS
                        assert row[0] > 0 and sum(row[1:3]) and sum(row[3:5])
            for cohort in arm["lines"].values():
                for line in cohort.values():
                    assert line["held_consistent"] == [True] * len(study.HELD)
                    assert line["joint_held_consistent"]
                    checked += len(study.HELD)
            for joint in arm["complementary"].values():
                signs = []
                for row in joint["refused_then_joint_signs"]:
                    assert sum(row) == study.STARTS
                    signs.append((row[1] - row[2] - row[3] + row[4]) / sum(row[1:]))
                np.testing.assert_allclose(
                    sum(signs[:3]) - signs[3], joint["S"], atol=1e-12
                )
    assert checked == 672


def test_radial_mass_form_and_reference_reject_different_alternatives():
    r = record()
    for lab in r["labs"]:
        arms = lab["arms"]
        for field in ("W+", "Z"):
            for arm in ("clock_gain", "radial", "read_and_feed"):
                assert covers(arms[arm]["response"][field]["fractional_change"], 0.25)
            assert covers(
                arms["clock_gain"]["response"][field]["fractional_change_against_hand"],
                0,
            )
            for arm in ("radial", "read_and_feed"):
                assert covers(
                    arms[arm]["response"][field]["fractional_change_against_hand"], 0.25
                )
            assert arms["radial"]["complementary"][field]["interval"][0] > 2.805
            assert arms["read_and_feed"]["complementary"][field]["interval"][1] < 1.421
        assert covers(
            arms["charged_only"]["response"]["W+"]["fractional_change_against_hand"],
            0.25,
        )
        assert covers(
            arms["charged_only"]["response"]["Z"]["fractional_change_against_hand"], 0
        )
        for p, threshold in (("port4", 0.53), ("port10", 0.42)):
            assert covers(
                arms["native"]["response"][p]["fractional_change_against_hand"], 0
            )
            assert covers(
                arms["live"]["response"][p]["fractional_change_against_hand"], 0
            )
            assert (
                arms["contrast"]["response"][p]["fractional_change_against_hand"][0]
                > threshold
            )
        for mode in arms.values():
            for tag in ("low", "high"):
                photon = mode["lines"][tag]["photon+"]["per_nominal_word"]
                assert photon[0] == 0 and photon[1] < 0.000042
        mass, probes, cal = study.chart()
        gw, gy = cal["material_rates"]
        h = study.gauge.hamiltonian(0, 64, 1.25 * mass, study.gauge.LIGHT)
        for name, eig in (
            ("W+", 1.25 * gw),
            ("Z", 1.25 * np.hypot(gw, gy)),
            ("photon+", 0.0),
        ):
            np.testing.assert_allclose(h @ probes[name], eig * probes[name], atol=1e-12)
