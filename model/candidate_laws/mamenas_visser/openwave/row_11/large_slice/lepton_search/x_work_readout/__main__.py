"""Predict X crossing work from phase readings made before the launch."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, eye, ones, zeros

from model.executable_model.carrier import cell

from ..persistent_x_loop.__main__ import lab
from ..x_gauss_work.__main__ import (
    H, OUT as PRELOAD, SIGNS, archive_panels, geometry, itinerary, lean_labels,
    meters, midpoint_response, work_response,
)


OUT = Path(__file__).with_name("receipt.json")
SHOTS = 2**24
CONFIDENCE_ERROR = 0.01


def incidence():
    raw_boundary, raw_curl, _ = geometry(lean_labels(cell()))
    boundary, curl = (Matrix(table.tolist()) for table in (raw_boundary, raw_curl))
    # The carrier lists vertex triples in ascending order. Orient their
    # boundaries consistently before adding or eliminating face readings.
    orientation, = curl.T.nullspace()
    assert all(abs(sign) == 1 for sign in orientation)
    curl = Matrix.diag(*orientation) * curl
    assert curl.T * ones(20, 1) == zeros(30, 1)
    green = (boundary * boundary.T + ones(12) / 12).inv()
    coulomb = boundary.T * green * (eye(12) - ones(12) / 12)
    transverse = eye(30) - coulomb * boundary
    lift = curl.T * (curl * curl.T + ones(20) / 20).inv()
    assert curl * lift == eye(20) - ones(20) / 20
    assert lift * curl == transverse and boundary * lift == zeros(12, 20)
    return boundary, curl, coulomb, transverse, lift, orientation


def read_reference(circulations, selected, seed, probability_radius, angular_radius):
    """Read two binary quadratures against a bypass on fresh field replicas."""
    expected = np.array([float(circulations[i]) for i in selected])
    angles = -float(H) * expected
    assert np.max(abs(angles)) + angular_radius < pi
    probabilities = (1 + np.array([np.cos(angles), np.sin(angles)])) / 2
    counts = np.random.default_rng(seed).binomial(SHOTS, probabilities)
    assert np.max(abs(counts / SHOTS - probabilities)) <= probability_radius
    cos_read, sin_read = 2 * counts / SHOTS - 1
    reads = -np.arctan2(sin_read, cos_read) / float(H)
    assert np.max(abs(reads - expected)) <= angular_radius / float(H)
    return reads, counts


def measure_work(launch, routes, boundary, curl, coulomb):
    return Matrix([
        Rational(gain.numerator, gain.denominator)
        for hops in routes for gain in meters(hops, launch, boundary, curl, coulomb)
    ])


def run():
    panels, archive = archive_panels()
    boundary, curl, coulomb, transverse, lift, orientation = incidence()
    routes = [itinerary(visits, SIGNS[0])[0] for _, _, _, visits in panels]
    assert len(routes) == 3 and routes[2] == routes[1]

    midpoint = midpoint_response(curl.T * curl, max(map(len, routes)))
    response = Matrix.vstack(*(work_response(hops, midpoint, transverse) for hops in routes[:2]))
    weights = response * lift
    assert weights * curl == response and weights.rank() == 6
    route_weights = [weights[:3, :], weights[3:, :]]
    assert all(matrix.rank() == 3 for matrix in route_weights)

    # Certify all ways to omit two faces by explicit matching-read controls.
    face_basis = eye(20)
    losses = []
    route_resolving_pairs = [0, 0]
    for left, right in combinations(range(20), 2):
        circulation = face_basis[:, left] - face_basis[:, right]
        invisible = lift * circulation
        delta = response * invisible
        assert curl * invisible == circulation and boundary * invisible == zeros(12, 1)
        assert delta == weights[:, left] - weights[:, right] and any(delta)
        for index, matrix in enumerate(route_weights):
            route_resolving_pairs[index] += int(matrix[:, left] != matrix[:, right])
        losses.append((max(map(abs, delta)), left, right))

    # Eliminate one face using the exact closed-surface sum. Choose the
    # omitted face by noise amplification alone, before reading a launch.
    def decoder(omitted):
        return Matrix.hstack(*(weights[:, face] - weights[:, omitted]
                               for face in range(20) if face != omitted))

    def amplification(matrix):
        return max(sum(map(abs, row)) for row in matrix.tolist())

    omitted = min(range(20), key=lambda face: amplification(decoder(face)))
    selected = [face for face in range(20) if face != omitted]
    decode = decoder(omitted)
    omitted_pair_visible, missing_left, missing_right = min(losses)
    hidden = lift * (face_basis[:, missing_left] - face_basis[:, missing_right])

    # Take the earlier cancellation preparation as a blind input to this
    # reader. Its settings never enter the decoder or face selection.
    preload_bytes = PRELOAD.read_bytes()
    warm = Matrix([Rational(value) for value in json.loads(preload_bytes)[
        "cold_magnetic_reference_transverse_launch"
    ]])
    launches = {"cold": zeros(30, 1), "commissioned": warm, "hidden_face_change": warm + hidden}
    cold_total = measure_work(coulomb[:, 8], routes[:2], boundary, curl, coulomb)
    probability_radius = sqrt(log(2 * len(launches) * 2 * len(selected) * 2 / CONFIDENCE_ERROR)
                              / (2 * SHOTS))
    angular_radius = asin(2 * sqrt(2) * probability_radius)
    coefficient_error = float(amplification(decode)) * angular_radius / float(H)
    floating_decoder = np.array(decode.tolist(), dtype=float)
    nominal = np.array(cold_total, dtype=float).ravel()

    results = {}
    for arm, (name, launch) in enumerate(launches.items()):
        assert boundary * launch == zeros(12, 1)
        circulate = curl * launch
        exact = cold_total + decode * Matrix([circulate[i] for i in selected])
        audited = measure_work(coulomb[:, 8] + launch, routes, boundary, curl, coulomb)
        assert Matrix.vstack(exact, exact[3:, :]) == audited
        banks = []
        for station in range(2):
            seed = [6_396_870, 1_000, station, arm]
            measured, counts = read_reference(
                circulate, selected, seed, probability_radius, angular_radius,
            )
            predictions = nominal + floating_decoder @ measured
            assert np.max(abs(predictions - np.array(exact, dtype=float).ravel())) <= coefficient_error
            banks.append({
                "seed": seed,
                "cos_plus_counts_by_face": counts[0].tolist(),
                "sin_plus_counts_by_face": counts[1].tolist(),
                "forecast_work_sweeps_1_and_2": np.round(predictions, 12).tolist(),
                "forecast_work_held_sweep_1000": np.round(predictions[3:], 12).tolist(),
            })
        results[name] = {
            "electric_circulations": list(map(str, circulate)),
            "exact_on_route_work_sweeps_1_2_and_1000": list(map(str, audited)),
            "matched_reference_banks": banks,
        }

    assert not any(cold_total + response * warm)
    assert all(work > 2 * coefficient_error for work in cold_total)
    assert omitted_pair_visible > 2 * coefficient_error
    assert response[3, :] * hidden == Matrix([[Rational(1, 30)]])
    for reference, altered in zip(results["commissioned"]["matched_reference_banks"],
                                  results["hidden_face_change"]["matched_reference_banks"], strict=True):
        assert altered["forecast_work_held_sweep_1000"][0] - (
            reference["forecast_work_held_sweep_1000"][0]
        ) > 2 * coefficient_error
    return {
        "archive": archive,
        "comparison_sweeps": [panel[0] for panel in panels],
        "crossing_indices_zero_based": [[i for i, (src, dst) in enumerate(hops) if src != dst] for hops in routes],
        "field_step_model_time": str(H),
        "prepared_profile_receipt_sha256": sha256(preload_bytes).hexdigest(),
        "face_index_and_orientation": [
            [list(face), int(sign)] for face, sign in zip(
                [face for face in combinations(range(12), 3)
                 if all(edge in lab.law.LABELLING for edge in combinations(face, 2))],
                orientation, strict=True,
            )
        ],
        "work_ranks_both_orders_and_each_alone": [6, 3, 3],
        "hidden_pair_controls_with_work_change_both_orders_and_each_alone": [
            len(losses), *route_resolving_pairs,
        ],
        "face_pair_with_weakest_maximum_work_change": [missing_left, missing_right],
        "weakest_maximum_work_change_for_unit_hidden_face_pair": str(omitted_pair_visible),
        "cold_baseline_work_sweeps_1_and_2": list(map(str, cold_total)),
        "omitted_face_in_the_complete_decoder": omitted,
        "measured_faces": selected,
        "full_face_work_coefficients": [[str(x) for x in row] for row in weights.tolist()],
        "maximum_error_amplification_from_face_circulation": str(amplification(decode)),
        "shots_per_face_quadrature_station_and_arm": SHOTS,
        "simultaneous_99_percent_probability_radius": round(probability_radius, 12),
        "simultaneous_99_percent_forecast_work_radius_model_units": round(coefficient_error, 12),
        "reads": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().write:
        OUT.write_text(report)
    elif OUT.read_text() != report:
        raise SystemExit("X work readout differs from the saved receipt")
    print("Verified the 190 missing-face controls and both prelaunch work reference banks.")
