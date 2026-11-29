"""One external mass scale applied to identified guide modes and a held atmospheric comparison."""

from itertools import product
from math import sqrt

# NuFIT 6.1 (November 2025), normal ordering with IC24 and SK atmospheric data.
SOURCE = "https://www.nu-fit.org/sites/default/files/v61.tbl-parameters.pdf"
SOLAR = (7.537e-5, 7.236e-5, 7.823e-5)
ATMOSPHERIC = (2.511e-3, 2.450e-3, 2.576e-3)


def positive_divide(numerator, denominator):
    if min(numerator) <= 0 or min(denominator) <= 0:
        raise ValueError("Both observables must be resolved above zero")
    n, nlo, nhi = numerator
    d, dlo, dhi = denominator
    return [n / d, nlo / dhi, nhi / dlo]


def positive_product(left, right):
    if min(left) < 0 or min(right) < 0:
        raise ValueError("A multiplicand has an unresolved sign")
    return [x * y for x, y in zip(left, right, strict=True)]


def difference(high, low):
    return [high[0] - low[0], high[1] - low[2], high[2] - low[1]]


def measured_masses(fits, codes):
    return [
        [fits[c]["fit_from_first_two"], *fits[c]["joint_mass_interval"]] for c in codes
    ]


def low_ratio(squares):
    def ratio(values):
        first, second, third = values
        return (third - first) / (second - first)

    if squares[1][1] <= squares[0][2] or squares[2][1] <= squares[1][2]:
        raise ValueError("The three measured mass bands do not resolve normal ordering")
    # A linear fractional function with a positive denominator reaches its extrema
    # at corners of this box. Each corner uses one shared lightest guide mass.
    bounds = [ratio(point) for point in product(*(row[1:] for row in squares))]
    return [ratio([row[0] for row in squares]), min(bounds), max(bounds)]


def predict(fits, codes, solar):
    """Fix the scale on the lower-offset spectrum's measured 21 gap exactly once."""
    lower_masses = measured_masses(fits, codes[:3])
    shifted_masses = measured_masses(fits, codes[3:])
    lower = [[m * m for m in row] for row in lower_masses]
    shifted = [[m * m for m in row] for row in shifted_masses]
    lower_solar = difference(lower[1], lower[0])
    scale = positive_divide(solar, lower_solar)
    ratios = {
        "low": low_ratio(lower),
        "shifted": positive_divide(difference(shifted[2], shifted[0]), lower_solar),
    }
    mass_scale = [sqrt(x) for x in scale]
    return {
        "eV2_per_chart_mass_squared": scale,
        "eV_per_chart_mass": mass_scale,
        "held_31_over_calibration_21": ratios,
        "held_delta31_eV2": {
            name: positive_product(solar, ratio) for name, ratio in ratios.items()
        },
        "shifted_21_cross_check_eV2": positive_product(
            scale, difference(shifted[1], shifted[0])
        ),
        "conditional_mode_masses_eV": {
            "low": [positive_product(row, mass_scale) for row in lower_masses],
            "shifted": [positive_product(row, mass_scale) for row in shifted_masses],
        },
    }


def compare(labs, codes):
    readers = []
    for lab in labs:
        result = predict(lab["fits"], codes, SOLAR)
        result["disjoint_from_held_three_sigma_band"] = {
            s: hi < ATMOSPHERIC[1] or lo > ATMOSPHERIC[2]
            for s, (_, lo, hi) in result["held_delta31_eV2"].items()
        }
        counts = lab["source_tag_to_guide_counts"]
        result["smallest_observed_mode_fraction_in_any_tag"] = min(
            min(row) / sum(row) for bank in counts.values() for row in bank
        )
        readers.append(result)
    return {
        "source": SOURCE,
        "fit_variant": "NuFIT 6.1 IC24 with SK atmospheric data, normal ordering",
        "interval_convention": "point, lower, upper; physical 3-sigma marginal input ranges with 99% simultaneous simulated flight intervals",
        "calibration": "only external input is delta21; each reader sets its scale on the low triplet and reuses it for the shifted triplet",
        "delta21_input_eV2": SOLAR,
        "delta31_held_eV2": ATMOSPHERIC,
        "physical_31_to_21_ratio": positive_divide(ATMOSPHERIC, SOLAR),
        "readers": readers,
    }
