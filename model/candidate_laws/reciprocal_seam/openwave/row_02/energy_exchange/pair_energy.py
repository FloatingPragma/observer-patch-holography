"""Exact controls for splitting a two-tag threshold using calibrated motion."""

import argparse
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path


OUT = Path(__file__).with_name("pair-energy.json")


def split_squared(rest_total, moving_total, cp):
    difference = moving_total**2 - rest_total**2
    if cp <= 0 or difference <= 0:
        raise ValueError(
            "The moving comparison must supply a nonzero momentum and energy gain"
        )
    split = moving_total**2 * (1 - 4 * cp**2 / difference)
    if not 0 <= split <= rest_total**2:
        raise ValueError(
            "The measured totals are incompatible with two nonnegative rest energies"
        )
    return split


def sqrt_exact(value):
    result = F(isqrt(value.numerator), isqrt(value.denominator))
    if result**2 != value:
        raise ValueError("The exact synthetic fixture requires a rational square root")
    return result


def calibrated_fixture(rest_total, cp, moving_total, faster, held_cp, held_total):
    # The reader sees one aggregate threshold at rest, one moving total and
    # the order of arrival. The two separate daughter energies are absent.
    split = split_squared(rest_total, moving_total, cp)
    gap = sqrt_exact(split)
    if (faster == "tie") != (gap == 0):
        raise ValueError("Time-of-flight order contradicts the common shell")
    r_charged = (rest_total - gap if faster == "charged" else rest_total + gap) / 2
    r_partner = rest_total - r_charged
    predicted = sqrt_exact(r_charged**2 + held_cp**2) + sqrt_exact(
        r_partner**2 + held_cp**2
    )
    if held_total != predicted:
        raise ValueError(
            "The independent moving-total reading differs from the prediction"
        )
    scale = F(511) / r_charged
    return {
        "measured_rest_pair_total": str(rest_total),
        "opposed_momentum_energy_scale": str(cp),
        "measured_moving_pair_total": str(moving_total),
        "earlier_arrival": faster,
        "inferred_rest_energy_square_difference": str(split),
        "inferred_energies_charged_and_partner": [str(r_charged), str(r_partner)],
        "held_out_opposed_momentum_energy_scale": str(held_cp),
        "held_out_measured_total": str(held_total),
        "held_out_predicted_total_keV_after_charged_anchor": str(scale * predicted),
    }


def run():
    # Two exact same-total controls. The independently specified momentum
    # and station measurements, rather than the tag labels, distinguish them.
    even = calibrated_fixture(F(156), F(160), F(356), "tie", F(104), F(260))
    odd = calibrated_fixture(F(156), F(160), F(364), "charged", F(27), F(168))
    return {
        "scope": "Exact synthetic calibration controls with supplied Lorentz-shell records",
        "equal_rest_pair": even,
        "unequal_rest_pair": odd,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    arguments = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    if arguments.verify:
        if result != OUT.read_text():
            raise ValueError("Pair energy controls have changed")
    else:
        print(result, end="")
