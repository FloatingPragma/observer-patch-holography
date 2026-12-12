"""Recompute the Row 4 count summary and lower bound from the pinned receipts."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


RECEIPTS = {
    "core-meter.json": "b57e52b2026fb4358390bc69ac56154097a756736ecaeaa46b83cc8519f8f6b4",
    "release-certificate.json": "f168da4588944475d2ad36af7196b9c184877e217f90b01d27cbfce8278a5a49",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_receipt(directory, name):
    source = (directory / name).read_bytes()
    require(sha256(source).hexdigest() == RECEIPTS[name], f"Digest mismatch for {name}")
    return json.loads(source)


def headline(directory):
    core = read_receipt(directory, "core-meter.json")
    certificate = read_receipt(directory, "release-certificate.json")
    pairs = core["four_followups_formed_pairs"]
    copies = core["independent_releases_per_axis"]
    axes = core["settings"]
    require(set(axes) == {"X", "Y", "Z"}, "Missing registered axis")
    require((core["level"], core["source_seed"], pairs, copies) == (202, 2026120202, 21, 128),
            "Unexpected source panel")

    native = 0
    control = 0
    for axis, readings in axes.items():
        formed = readings["four_followups_formed"]
        independent = readings["four_followups_destroyed_correlation"]
        require(formed == [pairs * copies, 0, 0], f"Unexpected native outcomes on {axis}")
        require(len(independent) == 3 and sum(independent) == pairs * copies,
                f"Incomplete control outcomes on {axis}")
        native += formed[0]
        control += independent[0]

    reading = certificate["level202_added_meter_readings"]
    require(reading["archive_sha256"] == RECEIPTS["core-meter.json"], "Mismatched certificate source")
    require(reading["opposite_sign_reads"] == native, "Mismatched native count")
    require(reading["joint_confidence"] == 0.99, "Mismatched confidence level")

    lower = Fraction(str(reading["singlet_probability_lower_bound_per_pair"]))
    family_error_per_pair = Fraction(1, 100 * pairs)
    resolution = Fraction(1, 1_000_000)
    # Certify the conservative rounding using exact integer powers.
    bound = ((1 + 2 * lower) / 3) ** (3 * copies)
    next_bound = ((1 + 2 * (lower + resolution)) / 3) ** (3 * copies)
    require(bound <= family_error_per_pair < next_bound, "Incorrect confidence bound")

    exact = {}
    for arm, report in certificate["exact_observer_probabilities"].items():
        opposite = sum(Fraction(p) for p in report["opposite_sign"].values())
        inferred = (opposite - Fraction(report["both_weak"])) / 2
        require(inferred == Fraction(report["singlet"]), f"Inconsistent meter effects for {arm}")
        exact[arm] = str(inferred)
    require(exact == {"native": "1", "quiet_twirl": "1/4", "phase_reversal": "0"},
            "Changed-law or sensitivity control differs")

    return {
        "enclosed_formations": core["internal_formation_count"],
        "formations_with_later_contact_at_both_ends": core["followed_formed_pairs"],
        "formations_with_two_later_contacts_per_end": pairs,
        "simulated_comparisons_per_arm": 3 * pairs * copies,
        "native_opposite_signs": native,
        "independent_marginals_opposite_signs": control,
        "simultaneous_confidence": reading["joint_confidence"],
        "singlet_probability_lower_bound_per_pair": float(lower),
        "exact_singlet_probabilities": exact,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parent / "data")
    args = parser.parse_args()
    print(json.dumps(headline(args.inputs), indent=2))
