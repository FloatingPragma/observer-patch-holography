"""Reduce the portable calibration columns without importing native model code."""

import argparse
import json
from pathlib import Path

from mpmath import iv


def contained(value, box):
    return float(value.a) >= box[0] and float(value.b) <= box[1]


def run(path):
    iv.dps = 60
    receipt = json.loads(path.read_text())
    answer = {}
    for kind, family in receipt["cases"].items():
        answer[kind] = {}
        for name, case in family.items():
            coefficients = [iv.mpf(v) for v in case["coefficient_intervals"]]
            columns = [iv.mpf(v) for v in case["held_native_column_intervals"]]
            assert len(coefficients) == len(columns) == len(case["native_column_order"])
            prediction = sum(a * b for a, b in zip(coefficients, columns, strict=True))
            discrepancy = prediction - iv.mpf(case["held_collar_target"])
            assert contained(prediction, case["held_collar_prediction"])
            assert contained(discrepancy, case["held_prediction_minus_target"])
            assert discrepancy.b < 0
            starts = receipt["binary_score_readout"]["trials_per_source_sign"]
            bound = receipt["binary_score_readout"]["bound"]
            step = receipt["source_step"]
            for label, data in case["acquisition"].items():
                probabilities = []
                for row in data["records"]:
                    assert row["score_plus"] + row["score_minus"] == starts
                    probabilities.append(row["score_plus"] / starts)
                mean = bound * (probabilities[1] - probabilities[0]) / step
                assert abs(mean - data["estimate"]) < 1e-9
                assert data["interval"][0] <= mean <= data["interval"][1], label
            for label, target in zip(
                case["calibration_controls"],
                case["selected_control_response_intervals"],
                strict=True,
            ):
                data = case["acquisition"][label]
                semantic = case["complete_entropy_semantic_halfwidths"][label]
                required = iv.mpf(data["interval"]) + iv.mpf([-semantic, semantic])
                assert contained(required, target), label
            answer[kind][name] = dict(
                held_prediction=[float(prediction.a), float(prediction.b)],
                prediction_minus_observation=[
                    float(discrepancy.a),
                    float(discrepancy.b),
                ],
            )
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "receipt",
        nargs="?",
        type=Path,
        default=Path(__file__).with_name("calibration.json"),
    )
    args = parser.parse_args()
    print(json.dumps(run(args.receipt), indent=2))
    print(
        "Portable raw-count and held-column reduction verified; no native model import"
    )


if __name__ == "__main__":
    main()
