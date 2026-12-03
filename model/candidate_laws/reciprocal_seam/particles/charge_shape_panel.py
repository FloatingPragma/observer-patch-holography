"""Compare one matched port detector across three abundant marked surface shapes.

From the RER checkout, run
python3 -B -m model.candidate_laws.reciprocal_seam.particles.charge_shape_panel --verify
to fetch and verify the deposited public meter. Use --measurement FILE for an offline copy.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import entr
from scipy.stats import chi2

from ..openwave.row_01.regional_moments import calibrated_turns


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "charge-shape-panel.json"
PUBLIC = ("https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/"
          "observations/tests/particle-search/defect-families/property-measurements.json")
SHA = "fee6bd7862d2d81f85c2f4112b372e6899bfa1163f4634e7cee3788a6f685f40"
SHAPES = ("single_seam_dipole", "extended_balanced_path", "path_with_internal_face_sum")
BOARDS = ("l13", "l202")


def binary_entropy(probability):
    """Bernoulli entropy in bits, including its continuous endpoint limits."""
    return (entr(probability) + entr(1 - probability)) / np.log(2)


def registered_expectation():
    unitaries, coefficients, _ = calibrated_turns()
    score = np.imag(np.diagonal(unitaries, axis1=1, axis2=2))
    plus = (1 + score) / 2
    known = binary_entropy(plus).mean(axis=0)
    information = (binary_entropy(plus.mean(axis=1)) - binary_entropy(plus).mean(axis=1)).mean()
    if not (np.allclose(coefficients @ score, [0, -1]) and np.isclose(*known)):
        raise ValueError("Signed charge calibration or equal port entropy changed")
    return {"charged_and_neutral_pointer_entropy_bits_at_uniform_known_word": round(float(known[1]), 12),
            "shape_information_with_lower_code_and_word_fixed_bits": 0,
            "fair_branch_information_given_uniform_word_bits": round(float(information), 12),
            "independently_calibrated_charge_upper_lower": [0, -1]}


def panel(package):
    charges = package["charge_panel"]["bookings"]
    colours = {(a["board"], a["component_id"]): a for a in package["added_colour_panel"]["bookings"]}
    group_counts = np.zeros((2, 3, 24, 2), dtype=np.int64)
    group_colours = np.zeros((2, 3, 2), dtype=np.int64)
    bookings = [[[] for _ in SHAPES] for _ in BOARDS]
    for a in charges:
        if a["shape"] not in SHAPES:
            continue
        board, shape = BOARDS.index(a["board"]), SHAPES.index(a["shape"])
        colour = colours[(a["board"], a["component_id"])]
        if (a["chart"] != 30 or any(a[k] != colour[k] for k in
                ("source", "partner", "receiver", "chart", "shape", "marked_seams"))):
            raise ValueError("Charge and colour readings lack the common preparation and chart")
        readings = np.asarray(a["meter"]["lower"]["accepted_heralds_and_Y_plus_clicks"], dtype=np.int64)
        if readings.shape != (24, 2) or np.any(readings[:, 0] <= readings[:, 1]) or np.any(readings[:, 1] < 1):
            raise ValueError("Unexpected herald or signed-port data")
        group_counts[board, shape] += readings
        finite = colour["branches"]["lower"]["finite_colour_loop"]
        group_colours[board, shape] += (finite["accepted"], finite["dark_count"])
        bookings[board][shape].append(a["component_id"])

    records = {}
    accepted_total = 0
    information_sum = 0.
    for b, board in enumerate(BOARDS):
        accepted, plus = group_counts[b, :, :, 0], group_counts[b, :, :, 1]
        # Condition on board and signed word. Weight each cohort by its actual
        # accepted count, treating each added meter exposure as one observation.
        by_shape = plus/accepted
        weighted_mean = plus.sum(axis=0)/accepted.sum(axis=0)
        information_bits_times_observations = (
            accepted.sum(axis=0)*binary_entropy(weighted_mean)
            - (accepted*binary_entropy(by_shape)).sum(axis=0)).sum()
        information_sum += information_bits_times_observations
        accepted_total += int(accepted.sum())
        summaries = {}
        for s, shape in enumerate(SHAPES):
            if len(set(bookings[b][s])) != 2:
                raise ValueError("Expected two distinct bookings per board and shape")
            summaries[shape] = {
                "component_ids": bookings[b][s], "accepted_lower_heralds": int(accepted[s].sum()),
                "Y_pointer_entropy_given_known_word_bits": round(float(
                    (accepted[s]*binary_entropy(by_shape[s])).sum()/accepted[s].sum()), 12),
                "per_signed_word_accepted_and_Y_plus": group_counts[b, s].tolist(),
                "finite_colour_loop_accepted_and_dark": group_colours[b, s].tolist(),
            }
        full = "level13_first_shard" if board == "l13" else "level202_r3000"
        native_spin = package["shape_angular_and_native_colour_audit"]["boards"][full]
        records[board] = {
            "per_shape": summaries, "empirical_information_bits_per_read": round(float(
                information_bits_times_observations/accepted.sum()), 12),
            "native_72_degree_chart_third_bookings_with_complete_shapes": native_spin[
                "72deg_spatial_chart_third_bookings_with_complete_shapes"],
        }
    # Stratified nominal LR goodness-of-fit for one Bernoulli probability per
    # board/word versus three. The reference assumes independent replica draws
    # conditional on heralds and settings. It is not a test on three particles.
    lr = 2*np.log(2)*information_sum
    degrees = len(BOARDS)*24*(len(SHAPES)-1)
    return {"selection": list(SHAPES),
            "native_and_added": "Native bookings define the geometry and endpoints. Twelve fixed bookings received extra held, lower-heralded charge and colour meters on matched copies. Shapes are comparison groups. No C3 character, generation, rest energy or spacetime-spin label was measured.",
            "registered_signed_meter": registered_expectation(), "records": records,
            "total_accepted_lower_heralds": accepted_total,
            "finite_colour_loop_total_accepted_and_dark": group_colours.sum(axis=(0,1)).tolist(),
            "empirical_information_shape_Y_given_board_and_signed_word_bits_per_read": round(
                float(information_sum/accepted_total), 12),
            "likelihood_ratio_homogeneity": {"statistic": round(float(lr), 8), "df": degrees,
                "asymptotic_p": round(float(chi2.sf(lr, degrees)), 9)},
            "scope": "Plug-in pointer information is a finite-sample statistic. The programmed common heralded weak stock and identical signed-word meter predict zero shape information. The experiment has distinct charge-sensitive branch responses. It measures neither defect information content nor mass."}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--measurement", type=Path, required=True,
                        help="Private v3 property-measurements.json from the original commissioned assay")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    source = args.measurement.read_bytes()
    if sha256(source).hexdigest() != SHA:
        raise ValueError("The public measurement receipt differs")
    result = {"public_input": PUBLIC, "input_sha256": SHA, **panel(json.loads(source)["measurements"])}
    if args.verify:
        if result != json.loads(OUTPUT.read_text()):
            raise SystemExit("Charge/shape meter result differs")
        print("Verified twelve named routes, signed charge readings and the colour controls")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
