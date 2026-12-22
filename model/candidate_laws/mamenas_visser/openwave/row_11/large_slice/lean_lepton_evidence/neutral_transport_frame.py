"""Test fixed and independently transported two-dimensional neutral readouts."""

import argparse
import json
from itertools import combinations
from math import log, sqrt
from pathlib import Path

import numpy as np

from .neutral_axis_leakage import fixed_phase, recorded_turns
from .neutral_phase_current import TOL
from .neutral_partner_return import axes, enroll


OUT = Path(__file__).with_name("neutral-transport-frame.json")
SHOTS = 2**24
SEEDS = (845221, 845229)


def fixed_plane_bound(turns):
    """Bound leakage of every fixed two-dimensional complex plane."""
    diagonal = [np.diag(np.array(c)/np.linalg.norm(c)) for c in ((1, -1, 0), (1, 1, -2))]
    identity = np.eye(3)
    basis = diagonal[:]
    for a, b in combinations(identity, 2):
        element = np.outer(a, b)
        basis += [(element + element.T)/sqrt(2), 1j*(element-element.T)/sqrt(2)]
    rotation_changes = np.asarray([[turn @ op @ turn.T - op for op in basis] for turn in turns])
    changes = rotation_changes.reshape(len(turns), 8, 9)
    gram = np.einsum("tij,tkj->ik", changes.conj(), changes).real / len(turns)
    # Independently check a conservative lower endpoint with a factorization
    # and row-sum residual, without relying on the returned eigenvalue alone.
    eig = np.linalg.eigvalsh(gram)
    floor = float(np.floor(eig[0]*5e6) / 1e7)
    assert floor > 0
    target = gram - floor*np.eye(8)
    cholesky = np.linalg.cholesky(target)
    inverse = np.linalg.inv(cholesky)
    scaled = inverse @ target @ inverse.T
    residual = np.linalg.norm(scaled - np.eye(8), np.inf)
    assert residual < 1e-8
    skew = np.array([[g[2, 1]-g[1, 2], g[0, 2]-g[2, 0], g[1, 0]-g[0, 1]] for g in turns])
    magnitudes = np.linalg.norm(skew, axis=1)
    assert min(magnitudes) > .1
    directions = skew / magnitudes[:, None]
    departure = max(float(np.linalg.norm(np.cross(a, b))) for a, b in combinations(directions, 2))
    assert departure > .05
    return {"distinct_nonparallel_rotation_axes_cross_norm_max": round(departure, 12),
            "trace_free_gram_eigenvalues": np.round(eig, 12).tolist(),
            "lower_endpoint_checked_by_factorization": floor,
            "factorized_identity_residual_maximum_row_sum": round(float(residual), 13),
            "lower_bound_on_average_axial_leakage_for_any_fixed_complex_two_plane": floor / 6}


def observe_plane(turns, frame, rng):
    circular, _, axis = axes(frame)
    axial = fixed_phase(axis).real
    np.testing.assert_allclose(axial @ axial, 1, atol=TOL, rtol=0)
    home = np.eye(3)
    pairs = tuple(combinations(range(3), 2))
    settings = np.array([*home, *((home[i]+home[j])/sqrt(2) for i, j in pairs)])
    radius = sqrt(log(2 * len(turns) * 6 * len(SEEDS) / .005) / (2 * SHOTS))
    # Invert the SWAP-minus probabilities. The overlap error is 2*radius.
    # Each recovered off-diagonal entry has twice that error. Its real
    # symmetric row norm is bounded by diagonal + twice the off-diagonal.
    norm_error = 10 * radius
    departure_floor = (norm_error / (1-norm_error))**2
    rare_event_allowance = 8 * log(len(turns) * len(SEEDS) * 2 / .005)
    rows = []
    for turn in turns:
        destination = turn @ axial
        probabilities = (1 - (settings @ destination)**2) / 2
        counts = [lab.binomial(SHOTS, probabilities) for lab in rng]
        correction_rates = []
        terminal_clicks, upper_bounds = [], []
        for bank, lab in zip(counts, rng, strict=True):
            assert max(abs(bank / SHOTS - probabilities)) <= radius
            overlap = 1 - 2 * bank / SHOTS
            matrix = np.diag(overlap[:3])
            for n, (i, j) in enumerate(pairs, start=3):
                matrix[i,j] = matrix[j,i] = overlap[n]-(overlap[i]+overlap[j])/2
            _, recovered = np.linalg.eigh(matrix)
            corrected = abs(recovered[:, -1] @ turn @ circular)**2
            assert sum(corrected) <= departure_floor
            correction_rates.append(corrected.tolist())
            detected = lab.binomial(SHOTS, corrected)
            # If a true probability exceeded this upper bound, these data
            # would be a lower-tail event below half their expected count.
            upper = np.maximum(2*detected, rare_event_allowance) / SHOTS
            assert np.all(upper < departure_floor)
            terminal_clicks.append(detected.tolist())
            upper_bounds.append(upper.tolist())
        original = abs(axial @ turn @ circular)**2
        rows.append({"six_calibration_minus_counts_by_station": [bank.tolist() for bank in counts],
                     "frozen_axis_leakage_per_circular_offer": np.round(original, 12).tolist(),
                     "transported_axis_leakage_per_circular_offer_by_station":
                         np.round(correction_rates, 12).tolist(),
                     "independent_transported_axial_click_counts_by_station_and_tag": terminal_clicks,
                     "independent_99_upper_bound_by_station_and_tag": np.round(upper_bounds, 12).tolist()})
    return rows, {"calibration_shots_per_station_and_setting": SHOTS,
                  "bank_seeds": SEEDS, "simultaneous_99_probability_margin": round(radius, 12),
                  "simultaneous_99_upper_bound_for_leakage_with_transported_axes":
                      round(departure_floor, 12)}


def run():
    _, reference, _, booking = enroll()
    dates = list(recorded_turns(booking))
    held = dates[1:]
    turns = [turn[:3, :3].real for _, _, _, _, turn in held]
    for turn in turns:
        np.testing.assert_allclose(turn @ turn.T, np.eye(3), atol=TOL, rtol=0)
        np.testing.assert_allclose(np.linalg.det(turn), 1, atol=TOL, rtol=0)
    bounds = fixed_plane_bound(turns)
    rows, calibration = observe_plane(turns, reference[:3, :3], [np.random.default_rng(s) for s in SEEDS])
    for row, (date, internal, gateway, *_turns) in zip(rows, held, strict=True):
        row.update({"sweep": date, "recorded_internal_and_gateway_words": [internal, gateway]})
    return {"booking": booking, "fixed_plane_test": bounds, "transported_plane_calibration": calibration, "held": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(data)
    elif json.loads(data) != json.loads(OUT.read_text()):
        raise SystemExit("Neutral transport-frame receipt differs")
    print("Verified fixed-plane closure bound and both held transported calibration records.")
