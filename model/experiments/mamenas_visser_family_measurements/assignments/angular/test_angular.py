import hashlib
import json

import numpy as np

from model.experiments.mamenas_visser_family_measurements.assignments.angular import (
    __main__ as experiment,
)


def test_sampled_harmonics_share_one_physical_chart():
    u, v = experiment.frames()
    for frame in (u, v):
        np.testing.assert_allclose(frame.T @ frame, 4 * np.eye(3), atol=2e-15)
        assert np.linalg.matrix_rank(frame[experiment.TRAIN]) == 3
    np.testing.assert_allclose(u.T @ v, 0, atol=1e-15)
    np.testing.assert_allclose(experiment.smooth_axes(u), v, atol=1e-15)
    np.testing.assert_allclose(experiment.cubic(u @ u.T), v @ v.T, atol=1e-15)
    x, y, z = u.T
    # An independent basis of the seven real homogeneous harmonic cubics.
    harmonics = np.column_stack(
        [
            x * y * z,
            x * (x * x - 3 * y * y),
            y * (3 * x * x - y * y),
            z * (x * x - y * y),
            x * (4 * z * z - x * x - y * y),
            y * (4 * z * z - x * x - y * y),
            z * (2 * z * z - 3 * x * x - 3 * y * y),
        ]
    )
    assert np.linalg.matrix_rank(harmonics) == 3
    np.testing.assert_allclose(harmonics, v @ (v.T @ harmonics / 4), atol=1e-15)
    assert not harmonics[:, 0].any()
    assert (
        abs(np.prod(experiment.unit_rows(experiment.SKY)[0]) - 1 / (3 * np.sqrt(3)))
        < 1e-15
    )


def test_registered_turns_and_signed_detector_null():
    archive = json.loads(experiment.sphere.EXCERPT.read_bytes())
    generators = experiment.law.generators(*experiment.law.port_vectors())
    for port in (3, 1):
        sector, expected, entries = experiment.site_history(archive, port)
        turn = np.eye(6, dtype=complex)
        for _, edge, sign in entries:
            terms = experiment.law.seam_terms(*(generators[i] for i in edge))
            turn = (
                experiment.law.seam_unitary(terms, np.sqrt(2) if sign == -1 else 0)
                @ turn
            )
        start = 3 * sector
        R = turn[start : start + 3, start : start + 3]
        np.testing.assert_allclose(R, expected, atol=2e-14)
        axes = np.vstack(
            [
                experiment.frames()[sector],
                experiment.smooth_axes(experiment.unit_rows(experiment.SKY)),
            ]
        )
        real = R @ np.diag([1.0, 0.0, 0.0]) @ R.conj().T
        null = experiment.detection(real, axes)
        np.testing.assert_allclose(null[:, 0], null[:, 2], atol=1e-15)
        launch = experiment.spin_effects(
            experiment.unit_rows(np.array([[2.0, -1.0, 3.0]]))[0]
        )[0]
        challenge = R @ launch @ R.conj().T
        probabilities = experiment.detection(challenge, axes)
        independent = np.array(
            [
                np.trace(challenge @ (1j * experiment.law.hat(axis))).real
                for axis in axes
            ]
        )
        np.testing.assert_allclose(
            probabilities[:, 0] - probabilities[:, 2], independent, atol=2e-14
        )


def test_held_records_and_invisible_direction():
    j = json.loads((experiment.HERE / "results.json").read_text())
    assert (
        j["archive_sha256"]
        == hashlib.sha256(experiment.sphere.EXCERPT.read_bytes()).hexdigest()
    )
    u, v = experiment.frames()
    sky = experiment.unit_rows(experiment.SKY)
    for site in j["sites"]:
        frame, off = (
            (u, sky) if site["sector"] == 0 else (v, experiment.smooth_axes(sky))
        )
        for kind, banks in site["launches"].items():
            for bank in banks:
                counts = np.array(bank["counts"])
                np.testing.assert_equal(
                    counts.sum(axis=1), np.full(20, experiment.SHOTS)
                )
                signed = (counts[:, 0] - counts[:, 2]) / experiment.SHOTS
                coefficient = np.linalg.solve(
                    frame[experiment.TRAIN], signed[experiment.TRAIN]
                )
                ports = [i for i in range(12) if i not in experiment.TRAIN]
                report = bank["analysis"]
                assert report["held_ports"] == 9 and report["held_sky_directions"] == 8
                assert (
                    abs(
                        max(abs(frame[ports] @ coefficient - signed[ports]))
                        - report["held_port_max_abs_error"]
                    )
                    < 1e-14
                )
                assert (
                    abs(
                        max(abs(off @ coefficient - signed[12:]))
                        - report["held_sky_max_abs_error"]
                    )
                    < 1e-14
                )
                assert report["held_max_fraction_of_simultaneous_bound"] < 1.0
                if kind == "archived_aligned":
                    assert np.max(abs(signed)) < j["signed_mean_simultaneous_radius"]
                elif site["sector"] == 1:
                    assert report["closest_physical_dipole_lower_rms"] > 0.5592
                else:
                    assert report["closest_physical_dipole_lower_rms"] == 0


def test_symmetry_atlas_contract():
    value = json.loads((experiment.HERE / "symmetry.json").read_text())
    assert set(value) == {
        "key",
        "group",
        "label",
        "sym",
        "lead",
        "rows",
        "finding",
        "sources",
    }
    assert value["key"] == "angular"
    assert all(
        len(row) == 2 and all(isinstance(cell, str) for cell in row)
        for row in value["rows"]
    )
    assert value["sources"] == [
        "wired_angular",
        "wired_angular_data",
        "angular_multiplets",
    ]
