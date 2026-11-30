"""Hold the second observer's phase banks out of the common-line comparison."""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.neutrinos.mass import calibration
from ....row_11.large_slice.lepton_search.four_collectors import measure as source

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "results.json"
RUNGS = (1, 2)


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def lines(clock, lab, level):
    low, high = clock["laboratories"][lab]["phase_radians_99"]
    return [level * low, level * high]


def check_pair(clock_a, clock_b):
    trials = []
    for i, j in product(RUNGS, repeat=2):
        discovery_a = lines(clock_a, 0, i)
        discovery_b = lines(clock_b, 0, j)
        order = (
            [0, 1] if discovery_a[1] < discovery_b[0]
            else [1, 0] if discovery_b[1] < discovery_a[0]
            else None
        )
        held_a = lines(clock_a, 1, i)
        held_b = lines(clock_b, 1, j)
        if order == [0, 1]:
            separation = difference(held_b, held_a)
        elif order == [1, 0]:
            separation = difference(held_a, held_b)
        else:
            separation = None
        # The same frequency would require these two local clock durations to
        # be in the ratio on the right. This is a necessary calibration only.
        duration_b_over_a = [held_b[0] / held_a[1], held_b[1] / held_a[0]]
        trials.append({
            "rungs": [i, j],
            "order_nominated_by_first_bank": order,
            "held_line_intervals_99": [held_a, held_b],
            "held_ordered_difference_99": separation,
            "time_duration_B_over_A_for_equal_frequency_99": duration_b_over_a,
            "held_rejects_equal_per_exposure_lines": separation is not None and separation[0] > 0,
        })
    return trials


def run():
    blob = source.RESULTS.read_bytes()
    archive = json.loads(blob)
    contacts = source.RECEIPT.read_bytes()
    assert sha256(contacts).hexdigest() == archive["archive_receipt_sha256"]
    phase_ratios = []
    for settings, recorded in zip(json.loads(contacts)["cases"], archive["cases"], strict=True):
        assert settings["donor"] == recorded["donor"]
        for arm, clock in zip(settings["arms"], recorded["receiver_clocks"], strict=True):
            first, last = arm["arrival_clock"]
            word = (source.turn(last) @ source.turn(first))[:3, :3]
            phases = np.sort(np.angle(np.linalg.eigvals(word)))
            for reader in clock["laboratories"]:
                lo, hi = reader["phase_radians_99"]
                assert 0 < lo <= phases[2] <= hi < np.pi
            np.testing.assert_allclose(phases, [-phases[2], 0, phases[2]], atol=2e-12, rtol=0)
            phase_ratios.append(float((phases[2] - phases[0]) / (phases[1] - phases[0])))
    np.testing.assert_allclose(phase_ratios, np.full(9, 2), atol=2e-12, rtol=0)
    cases = [{
        "donor_row": case["donor"]["core_row"],
        "comparisons": [
            {"receiver_indices": [i, j], "line_pairs": check_pair(a, b)}
            for (i, a), (j, b) in combinations(enumerate(case["receiver_clocks"]), 2)
        ],
    } for case in archive["cases"]]
    pairs = [pair for case in cases for pair in case["comparisons"]]
    trials = [test for pair in pairs for test in pair["line_pairs"]]
    assert len(cases) == 4 and len(pairs) == 6 and len(trials) == 24
    rejected = [test for test in trials if test["held_rejects_equal_per_exposure_lines"]]
    return {
        "phase_receipt_sha256": sha256(blob).hexdigest(),
        "phase_interval_coverage": 0.99,
        "enrolled_donors": len(cases),
        "enrolled_receiver_pairs": len(pairs),
        "enrolled_rung_pairs": len(trials),
        "held_rejections": len(rejected),
        "single_local_triplet_normal_ordering_unwrapped_phase_ratio": {
            "timed_receiver_words": len(phase_ratios),
            "largest_over_lower_adjacent_phase_gap": 2,
            "NuFIT_IC24_with_SK_31_over_21_central_and_marginal_envelope":
                calibration.positive_divide(calibration.ATMOSPHERIC, calibration.SOLAR),
        },
        "smallest_held_positive_separation": min(
            (trial["held_ordered_difference_99"][0] for trial in rejected), default=None
        ),
        "smallest_time_calibration_factor_for_equal_frequency": min(
            max(1.0, lo, 1 / hi)
            for lo, hi in (
                trial["time_duration_B_over_A_for_equal_frequency_99"] for trial in trials
            )
        ),
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(raw)
    elif raw != RECEIPT.read_text():
        raise ValueError("Held clock-line comparison was not reproduced")
    print(
        result["held_rejections"], "of", result["enrolled_rung_pairs"],
        "rejected. Smallest held separation:", result["smallest_held_positive_separation"],
    )


if __name__ == "__main__":
    main()
