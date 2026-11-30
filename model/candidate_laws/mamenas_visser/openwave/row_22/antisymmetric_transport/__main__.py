"""Compare antisymmetric charge-coded material returns on archived port pairs."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..archive_colour_families.measure import RECEIPT as ARCHIVE
from ..archive_colour_families.measure import replay_owner
from ..lean_10m_evidence.collective_readout import recorded_owners


OUT = Path(__file__).with_name("receipt.json")
TOL = 8e-12
SHOTS = 2**21
SEEDS = (756727, 756739)
EYE = np.eye(3)
WEDGE = np.column_stack([(np.kron(EYE[left], EYE[right]) - np.kron(EYE[right], EYE[left])) / sqrt(2)
                         for left, right in ((1, 2), (2, 0), (0, 1))])


def check_gains(relative):
    """Compare the actual signed projection with the relative-turn formula."""
    compressed = WEDGE.T @ np.kron(EYE, relative) @ WEDGE
    cosine = (relative.trace() - 1) / 2
    np.testing.assert_allclose(compressed, (relative.trace() * EYE - relative.T) / 2, atol=TOL)
    gains = np.linalg.eigvalsh(compressed.T @ compressed)
    expected = [cosine**2, (1 + cosine) / 2, (1 + cosine) / 2]
    np.testing.assert_allclose(gains, sorted(expected), atol=TOL)
    return float(cosine), np.array(expected)


def enroll():
    booked = {}
    for owner in recorded_owners():
        marked = [p for p in range(12) if owner["sector_word"] >> p & 1]
        for sweep, (frames, _) in replay_owner(owner).items():
            dated = booked.setdefault(sweep, {})
            for p, q in combinations(marked, 2):
                left, right = frames[p], frames[q]
                relative = left.T @ right
                cosine, gains = check_gains(relative)
                np.testing.assert_allclose(WEDGE.T @ np.kron(left, right) @ WEDGE,
                                           left @ WEDGE.T @ np.kron(EYE, relative) @ WEDGE, atol=TOL)
                dated[(owner["reported_row"], p, q)] = (relative, cosine, gains)
    assert set(booked) == {1, 48, 1000}
    return booked


def reference_frame(relative):
    _, axes = np.linalg.eigh((relative + relative.T) / 2)
    axis = axes[:, -1]
    axis *= np.sign(axis[np.argmax(abs(axis))])
    reference = EYE[np.argmin(abs(axis))]
    transverse = np.cross(axis, reference)
    transverse /= np.linalg.norm(transverse)
    frame = np.array([axis, transverse, np.cross(axis, transverse)])
    np.testing.assert_allclose(frame @ frame.T, EYE, atol=TOL)
    np.testing.assert_allclose(relative @ axis, axis, atol=TOL)
    return frame


def laws(operator, vector, multiplier):
    stock = WEDGE @ vector
    complete = operator @ stock
    antisymmetric = (complete.reshape(3, 3) - complete.reshape(3, 3).T).ravel() / 2
    moved = antisymmetric * multiplier
    acceptance = np.linalg.norm(moved)**2
    real, imaginary = [np.linalg.norm((stock + phase * moved) / 2)**2 for phase in (1, -1j)]
    kept = (1 + acceptance) / 2
    comparisons = [[bright, kept - bright, 1 - kept] for bright in (real, imaginary)]
    reference = np.vdot(stock, moved)
    np.testing.assert_allclose([2 * real - kept, 2 * imaginary - kept], [reference.real, reference.imag],
                               atol=TOL)
    return np.array([[acceptance, 1-acceptance, 0], *comparisons])


def run():
    booked = enroll()
    initial = min(booked[1], key=lambda key: abs(booked[1][key][1] + .5))
    held = min(booked[1000], key=lambda key: abs(booked[1000][key][1] + .5))
    controls_frame = reference_frame(booked[1000][held][0])
    axis = controls_frame[0]
    cross = np.cross(axis, EYE).T
    relative_cubic = np.outer(axis, axis) - (EYE - np.outer(axis, axis)) / 2 + sqrt(3) * cross / 2
    check_gains(relative_cubic)
    z = np.exp(2j*pi/3)
    cases = {}
    for sweep, dated in booked.items():
        relative, cosine, gains = dated[initial]
        cases[f"enrolled_at_sweep_{sweep}"] = (EYE, relative, reference_frame(relative), 1, gains, [sweep, *initial])
    relative, cosine, gains = booked[1000][held]
    cases["closest_held_quarter_rate"] = (EYE, relative, controls_frame, 1, gains, [1000, *held])
    cases["relative_cubic_turn"] = (EYE, relative_cubic, controls_frame, 1, [.25]*3, None)
    cases["matched_turns"] = (EYE, EYE, controls_frame, 1, [1.]*3, None)
    cases["positive_phase_on_both"] = (z*EYE, z*EYE, controls_frame, .5, [.25]*3, None)
    cases["conjugate_phase_on_both"] = (z.conjugate()*EYE, z.conjugate()*EYE, controls_frame, .5, [.25]*3, None)
    cases["positive_phase_on_one"] = (z*EYE, EYE, controls_frame, .5, [.25]*3, None)
    # Cover both the sharp yes/no count and both signed means per setting.
    log_factor = log(2 * len(cases) * 3 * 3 * len(SEEDS) / .01)
    prob_error = sqrt(log_factor / (2 * SHOTS))
    contrast_error = 2 * prob_error
    comparators = [np.random.default_rng(seed) for seed in SEEDS]
    panels = {}
    for name, (left, right, probes, multiplier, expected, address) in cases.items():
        probabilities = np.array([laws(np.kron(left, right), vector, multiplier) for vector in probes])
        np.testing.assert_allclose(probabilities[:, 0, 0], expected, atol=TOL)
        contrasts = probabilities[:, 1:, 0] - probabilities[:, 1:, 1]
        np.testing.assert_allclose(contrasts[:, 1], {
            "positive_phase_on_both": -sqrt(3)/4,
            "conjugate_phase_on_both": sqrt(3)/4,
            "positive_phase_on_one": sqrt(3)/4,
        }.get(name, 0), atol=TOL)
        banks = []
        for rng in comparators:
            bank = np.array([[rng.multinomial(SHOTS, np.clip(row, 0, 1) / np.clip(row, 0, 1).sum())
                              for row in comparison] for comparison in probabilities])
            means = (bank[:, 1:, 0] - bank[:, 1:, 1]) / SHOTS
            np.testing.assert_allclose(means, contrasts, atol=contrast_error, rtol=0)
            np.testing.assert_allclose(bank[:, 0, 0] / SHOTS, expected, atol=prob_error, rtol=0)
            banks.append(bank.tolist())
        panels[name] = {"booking_sweep_row_ports": address, "sharp_minus_probabilities": np.round(expected, 12).tolist(),
                        "signed_real_and_quarter_turn": np.round(contrasts, 12).tolist(),
                        "counts_by_probe_then_setting_then_outcome": banks}
    return {
        "archive_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "complete_pair_census_by_sweep": {
            str(sweep): [[*address, round(cosine, 12), np.round(gains, 12).tolist()]
                         for address, (_, cosine, gains) in dated.items()]
            for sweep, dated in booked.items()
        },
        "sweep_one_calibration_pair": initial,
        "bank_seeds": SEEDS,
        "shots_per_setting": SHOTS,
        "simultaneous_99_probability_radius": round(prob_error, 12),
        "simultaneous_99_signed_mean_radius": round(contrast_error, 12),
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("Antisymmetric transport records differ from the receipt")
    print("Verified antisymmetric acceptance, archived held pairs and matched cubic phase controls.")
