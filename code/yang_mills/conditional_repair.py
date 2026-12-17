"""Rational certificates for the compact-link argument in Section 23.

Only the analytic estimates in the paper control all representations.
These calculations use no fitted vacuum, detector lag or spectral truncation.
"""

import json
from fractions import Fraction as F


def rational(x, minimum=0):
    if type(x) not in (int, F) or x < minimum:
        raise ValueError("Expected an exact rational above the stated lower bound")
    return F(x)


def box(kappa, diagonal, pair, row, d, s, r):
    """Test the three first-contact inequalities and the transfer comparison."""
    kappa, diagonal, pair, row, d, s, r = map(
        rational, (kappa, diagonal, pair, row, d, s, r)
    )
    if not min(kappa, d, s, r):
        raise ValueError("Curvature and box widths must be positive")
    margins = {
        "diagonal": kappa * d - diagonal - 2 * d**2 - 2 * s * r,
        "one_pair": 2 * kappa * s - pair - 4 * d * s - 2 * r * s,
        "row": 2 * kappa * r - row - 4 * d * r - 2 * r**2,
    }
    c = kappa - 2 * d
    result = {"margins": margins, "certified": min(margins.values()) > 0 and c > 2 * r}
    if result["certified"]:
        result.update(
            conditional_curvature_lower=c,
            repair_gap_at_unit_rate_per_link=1 - 2 * r / c,
            physical_gap_lower_in_electric_units=c - 2 * r,
        )
    return result


def colour(b=F(1, 16), z=F(26, 25), *, valence=4, shared=1):
    """Each distinct pair of links occurs in at most 'shared' simple squares."""
    b, z = rational(b), rational(z, 1)
    if any(type(x) is not int or x < 1 for x in (valence, shared)) or shared > valence:
        raise ValueError("Require positive integer counts with shared <= valence")
    return box(
        F(3, 4),
        valence * b / 6,
        shared * b * z / 6,
        3 * valence * b * z / 6,
        F(9, 100),
        F(3, 200),
        F(4, 25),
    )


def square():
    """Check the Haar moment bounds using strict rational enclosures."""
    # j is a one-link derivative of the potential in electric units.
    kappa, haar_gap, slope2, links = F(3, 4), F(4, 3), F(1, 6), 4
    top = F(1, 16)
    j2 = (links * top) ** 2 * slope2
    var_v = j2 / kappa**2 / haar_gap
    mean2 = 4 * slope2 * j2 / (kappa * haar_gap) ** 2
    w2, w4 = F(1, 18), F(1, 108)
    main, error, moment = F(23, 100), F(12, 100), F(41, 100)
    a = F(1, 12)
    if not (
        main**2 < (1 - var_v) * w2
        and error**2 > var_v
        and moment**2 > w4 / w2
        and a * a >= mean2
        and main - error * (moment + a) > F(1, 6)
    ):
        raise ArithmeticError("Square variance could not be certified")
    # Trial lambda = b/6. The lower bound on m/b decreases in b.
    trial = (F(1, 3) - (top + 4 * haar_gap) / 36) / (18 + (top / 6) ** 2)
    if not (trial > F(1, 108) and (1 - mean2) / 108**2 > F(1, 110) ** 2):
        raise ArithmeticError("Order effect not certified")
    return {
        "conditional_sqrt_density_variance_upper": var_v,
        "conditional_square_abs_mean_upper": a,
        "square_variance_lower": F(1, 36),
        "physical_gap_upper_in_electric_units": links * slope2 * 36,
        "two_square_mean_over_positive_b_lower": F(1, 108),
        "relative_commutator_norm_over_positive_b_lower": F(1, 110),
    }


def growth(absolute_contrast, error, distance, lag_difference=1):
    """Lower bound for alpha times the distance-weighted mixed derivative sum.

    Applies to the two distances and the norm bounds in the paper.
    Distance is a lower bound on the graph separation of the supports.
    """
    signal, error, distance, lag = map(
        rational, (absolute_contrast, error, distance, lag_difference)
    )
    if not distance or not lag:
        raise ValueError("Require distinct supports and increasing delays")
    return (distance * max(F(0), signal - 4 * error)) ** 2 / lag


def spatial_control():
    """One change of preparation, with the two possible positions in Section 23."""
    theta, r = F(1, 4), F(4, 25)
    nu = theta - r
    root = F(4, 5)
    if not (root**2 * theta == r and nu > 0):
        raise ArithmeticError("Weighted one-form calculation failed")
    change, distance = F(1, 16), 512
    weight = F(25, 26) ** distance
    bound = change * F(2, 3) * 2 / nu**2 * weight
    # Round the exact rational strictly upward at 1e-12 resolution.
    rounded = F(1 + bound * 10**12 // 1, 10**12)
    if not (bound < rounded < F(2, 10**8)):
        raise ArithmeticError("Insufficient separation for the stated precision")
    return {
        "weighted_gradient_decay_in_electric_units": nu,
        "correlation_variation_prefactor": 1 / (1 - root) ** 2,
        "separation_in_link_steps": distance,
        "remote_mean_change_upper": rounded,
        "local_mean_change_lower": change / 108,
    }


def report():
    delta = F(1, 10**13)
    return {
        "domain": "Full SU(3) links, simple squares. At most four per link and one per pair. Fixed spacing.",
        "electric_coefficient": "alpha from calibrated observer delays",
        "maximum_magnetic_coefficient": F(1, 16),
        "distance_weight_base": F(26, 25),
        "fixed_spacing": colour(),
        "detector": square(),
        "one_square_change": spatial_control(),
        "controls_for_this_box_only": {
            "magnetic_coefficient_1_over_15": colour(F(1, 15)),
            "two_shared_squares": colour(shared=2),
        },
        "refinement_test": {
            "contrast": delta,
            "growth_per_squared_link_distance": growth(delta, 0, 1),
            "at_resolution_limit": growth(delta, delta / 4, 1),
        },
        "continuum_gap_claim": False,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
