"""Test whether a fixed two-orbital neutral reference closes on later bookings."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.dynamic_slice import rotation
from ..boson_search import photon_routes_replay as routes
from .neutral_partner_return import SCORE, TOL, axes, comparison, enroll


OUT = Path(__file__).with_name("neutral-axis-leakage.json")
SHOTS = 2**25
SEEDS = (845021, 845023)


def fixed_phase(vector):
    pivot = vector[np.argmax(abs(vector))]
    return vector * pivot.conjugate() / abs(pivot)


def recorded_turns(booking):
    geometry = json.loads(routes.CENSUS.read_bytes())
    owners = geometry["enrolled_owners"]
    a, b, slot_a, slot_b, p, q, _ = next(
        edge for edge in geometry["enrolled_links"]
        if edge[-1] and list(edge[4:6]) == booking["intervening_gateway_ports"]
        and owners[edge[0]]["row"] == booking["owner_row"]
    )
    banks = routes.baseline_words(json.loads(routes.SOURCE.read_bytes()), owners)
    for sweep in sorted(banks):
        if sweep != 1 and (sweep <= 500 or not sweep % 2):
            continue
        bank = banks[sweep][0]
        shared = int(bank[a, 30+slot_a])
        assert shared == int(bank[b, 30+slot_b])
        seam = int(bank[a, 28])
        yield sweep, seam, shared, rotation(*booking["internal_ports"], seam.bit_count()), rotation(p, q, shared.bit_count())


def signed_scores(first, transit, neutral, charged, last_turns):
    a, b = neutral
    readings = np.zeros((2, 2))
    for mode, phase in enumerate((1, 1j)):
        for setting, sign in enumerate((1, -1)):
            u = first[:3, :3].conj().T @ (a + phase*sign*b) / sqrt(2)
            v = first[3:, 3:].conj().T @ charged
            incoming = np.zeros((6, 6), complex)
            incoming[:3, 3:] = np.outer(u, v)
            laws = [
                comparison("retained", incoming, first, transit, second)
                for second in last_turns
            ]
            np.testing.assert_allclose(laws, np.broadcast_to(laws[0], (9, 8)), atol=TOL, rtol=0)
            np.testing.assert_allclose(laws[0][1::2].sum(), .5, atol=TOL, rtol=0)
            readings[mode, setting] = SCORE @ laws[0]
    return readings


def run():
    _, reference, _, booking = enroll()
    circular, _, axial = axes(reference[:3, :3])
    marked, _, _ = axes(reference[3:, 3:])
    plus, axial = fixed_phase(circular[:, 0]), fixed_phase(axial)
    partner = fixed_phase(marked[:, 0])
    last_turns = [rotation(*booking["internal_ports"], count) for count in range(9)]
    dates = list(recorded_turns(booking))
    # All original odd sweeps after 500 in the pinned extract are held.
    # Calibrate the two axes on sweep 1 only.
    radius = sqrt(2 * log(2 * len(dates) * 4 * len(SEEDS) / .005) / SHOTS)
    axial_radius = sqrt(log(2 * len(dates) * len(SEEDS) / .005) / (2 * SHOTS))
    rng = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    for date, seam_word, word, first, transient in dates:
        clear_turn = transient[:3, :3]
        # Independent axial detector on a single circular offer. Moving
        # phases inside the two-dimensional circular code cannot explain it.
        leak = abs(np.vdot(axial, clear_turn @ plus))**2
        axial_counts = [int(lab.binomial(SHOTS, leak)) for lab in rng]
        axial_resolved = min(axial_counts) / SHOTS > axial_radius
        # For each mode, separately read the signed contrast of two offers
        # with identical input axis populations and opposite coherence.
        scores = signed_scores(first, transient, (plus, axial), partner, last_turns)
        # A sign-weighted measurement has probabilities for -1, 0, +1.
        # The total one-mark transfer probability is 1/2 at every setting.
        laws = np.stack((.25-scores/2, np.full((2, 2), .5), .25+scores/2), axis=-1)
        counts = np.array([[lab.multinomial(SHOTS, p) for p in laws.reshape(4, 3)] for lab in rng])
        estimates = (counts[:, :, 2] - counts[:, :, 0]).reshape(2, 2, 2) / SHOTS
        difference = estimates[:, :, 0]-estimates[:, :, 1]
        # Two per-setting errors add in the difference.
        np.testing.assert_allclose(scores, np.clip(scores, -.5, .5), atol=TOL, rtol=0)
        prediction = scores[:, 0] - scores[:, 1]
        assert np.all(abs(difference - prediction) <= 2*radius)
        assert all(abs(k / SHOTS - leak) <= axial_radius for k in axial_counts)
        resolved = [bool(np.all(difference[:, k] > 2*radius) or np.all(difference[:, k] < -2*radius))
                    for k in range(2)]
        rows.append({"sweep": date, "internal_and_gateway_bytes": [seam_word, word],
                     "circular_input_axial_click_probability": round(float(leak), 12),
                     "axial_click_counts_by_station": axial_counts, "axial_resolved_at_both": axial_resolved,
                     "exact_score_by_input_phase_pair": np.round(scores, 12).tolist(),
                     "counts_by_station_phase_setting_and_score": counts.reshape(2, 2, 2, 3).tolist(),
                     "phase_pair_score_differences_by_station": difference.tolist(), "resolved_at_both": resolved})
    calibration, *held = rows
    assert not calibration["axial_resolved_at_both"]
    assert not any(calibration["resolved_at_both"])
    assert any(any(row["resolved_at_both"]) for row in held)
    assert any(row["axial_resolved_at_both"] for row in held)
    return {"booking": booking, "shots_per_bank_and_setting": SHOTS, "bank_seeds": SEEDS,
            "simultaneous_99_phase_pair_score_margin": round(2*radius, 12),
            "simultaneous_99_axial_probability_margin": round(axial_radius, 12),
            "phase_pair_order": ["real_quadrature", "imaginary_quadrature"],
            "count_order": [-1, 0, 1], "calibration": calibration, "held": held,
            "matched_closure_control": "Retained return, all nine terminal local counts; all offered starts included"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("Neutral axial leakage or retained phase receipts changed")
    print("Verified the frozen neutral reference on all seven held bookings.")
