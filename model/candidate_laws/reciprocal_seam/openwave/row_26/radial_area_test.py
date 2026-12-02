"""Check whether a calibrated radial guide and fixed proper volume determine boundary area."""
import argparse
from hashlib import sha256
import json
from math import acos, comb, isclose, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
INPUT = HERE.parents[1] / "v3/spacetime/radial-acquisition.json"
RESULT = HERE / "radial-area-test.json"


def check_guide(data):
    """Reconstruct both sources at both ends from the signed detector measurements."""
    path = data["selected_shared_receipt_path"]
    arm = data["added_path_experiment"]
    tests = []
    for receiver in arm["endpoint_results"]:
        first, second, third = receiver["measured_gain_reference_first_three"]
        for trial in receiver["tests"]:
            b1, b2 = trial["first_two_measured_amplitudes"]
            ratio = b2 / (sqrt(second / first) * b1)
            position = (len(path) + 1) * acos(ratio / 2) / pi - 1
            predicted = sqrt(third / first) * b1 * (ratio**2 - 1)
            if not isclose(position, trial["inferred_range_in_seam_units"], abs_tol=1e-5):
                raise ValueError("Range computed from archived amplitudes disagrees")
            if not isclose(predicted, trial["predicted_signed_third"], abs_tol=1e-6):
                raise ValueError("Held prediction computed from archived amplitudes disagrees")
            low, high = trial["prediction_interval"]
            error = arm["joint_99_amplitude_error"]
            if not low - error <= trial["held_signed_third"] <= high + error:
                raise ValueError("Held measurement misses its reported allowance")
            tests.append({"source": trial["source"], "receiver": receiver["receiver"],
                          "range_from_rounded_signed_readings": round(position, 6),
                          "third_mode_prediction": round(predicted, 6),
                          "held_third_mode": trial["held_signed_third"]})
    return tests


def check_geometry():
    # y=r/R. A primitive of y^2 h(y) is F=8 y^5 (y^2-1)/(1+y^2)^4.
    # Check the exact derivative numerator after multiplying through by (1+y^2)^5.
    numerator = {5: -8, 7: 8}
    derivative = {}
    for power, coeff in numerator.items():
        derivative[power - 1] = derivative.get(power - 1, 0) + power * coeff
        derivative[power + 1] = derivative.get(power + 1, 0) + (power - 8) * coeff
    if derivative != {4: -40, 6: 80, 8: -8} or sum(numerator.values()) != 0:
        raise ValueError("Fixed-volume identity failed")
    # 16(1+t)^5 - 8t(t^2+10t+5) has only positive coefficients for t=y^2.
    # Hence |h| < 16 at every radius and both spatial metrics are regular.
    bounds = [16 * comb(5, k) for k in range(6)]
    for power, coeff in ((1, 40), (2, 80), (3, 8)):
        bounds[power] -= coeff
    if min(bounds) <= 0 or sum(derivative.values()) != 2**5:
        raise ValueError("Metric positivity or boundary normalization failed")
    cases = []
    for sign in (-1, 0, 1):
        area_ratio = (16 + sign) / 16
        cases.append({"angular_perturbation": f"{sign}/16",
                      "proper_volume_over_flat_volume": 1,
                      "boundary_area_over_flat_area": area_ratio,
                      "equatorial_circumference_over_2pi_R": round(sqrt(area_ratio), 9)})
    return cases


def measure(source):
    raw = source.read_bytes()
    data = json.loads(raw)
    return {"construction": "Reciprocal Seam v3, Level 1, registered nine-site added guide",
            "range_receipt_sha256": sha256(raw).hexdigest(), "route": data["selected_shared_receipt_path"],
            "readings": check_guide(data),
            "control_family": "Static spherically symmetric comparison metrics, with the same time and radial line elements and the same one-dimensional guide operation. R is the comparison ball's radial proper distance. The angular metric factor is 1 + (sign/16) h(r/R).",
            "cases": check_geometry(),
            "scope": "Tests what the measured one-dimensional guide determines, even granting it as a proper radial ruler. These are kinematic alternatives. No identification of the guide as a bulk wave, a stress source, or an Einstein solution is made."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, default=INPUT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure(args.input)
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise ValueError("Proper-ruler comparison differs from its receipt")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
