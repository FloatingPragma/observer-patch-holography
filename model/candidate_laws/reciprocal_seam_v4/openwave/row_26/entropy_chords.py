"""Conditional chord targets from two finite entropy registers, in nats."""

from decimal import Decimal, localcontext
from fractions import Fraction
import json
from math import pi
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
C = Fraction(1, 2048)


def source(x, y):
    """Invert two exterior contrasts under the supplied three-count law."""
    return (64 * y - 41 * x) / 106, (48 * y - 44 * x) / 53


def gain(p, refined=False):
    """Finite endpoint contrast and the same step times the central derivative."""
    with localcontext() as ctx:
        ctx.prec = 45
        p = Decimal(p)
        size = Decimal("0.6" if refined else "1")
        step = Decimal(C.numerator) / C.denominator

        def variable(z):
            return -z * z.ln() - (size - z) * (size - z).ln()

        delta = variable(p + step / 2) - variable(p - step / 2)
        tangent = step * ((size - p) / p).ln()
        return {
            "finite_gain": float(delta),
            "linear_gain": float(tangent),
            "eta_L_linear": -5 * float(tangent) / (4 * pi),
            "eta_J_linear": 5 * float(tangent) / (2 * pi),
        }


def floor(delta, slack=0, area_error=0, edge_error=0):
    """Necessary lower bound for eta times the weighted sum of J_high + 2 L_low.

    All allowances are nonnegative and already multiplied by eta where needed.
    The chord combination uses weights 1/3,1/3,1 (without normalization).
    """
    if min(slack, area_error, edge_error) < 0:
        raise ValueError("Negative allowance")
    return 5 * (delta - slack - area_error) / (2 * pi) - 55 * edge_error


def matched_energy():
    # In units of the fixed-crossing energy increment, pi*C/4.
    # The boundary-only and fixed-crossing controls form a basis.
    out = {}
    for name, a, b in (
        ("fixed", C, 0),
        ("crossing_only", 0, C / 2),
        ("balanced", C, C / 2),
        ("four_count_null", C, 32 * C / 21),
    ):
        x, y = 6 * a - 4 * b, (88 * a - 41 * b) / 16
        recovered, across = source(x, y)
        assert (recovered, across) == (a, b)
        out[name] = {
            "x_over_C": str(x / C),
            "y_over_C": str(y / C),
            "central": str(a / C),
            "active": str((a + 2 * b) / C),
            "crossing_weight": str(2 * b / C),
        }
    return out


def receipt():
    controls = {}
    for case, b in (("equal_switch_work", C / 2), ("fixed_crossing_price", 0)):
        x, y = 6 * C - 4 * b, (88 * C - 41 * b) / 16
        ca, ba = source(x, y)
        controls[case] = dict(x=str(x), y=str(y), c=str(ca), b=str(ba))
    binary = gain("0.30")
    threshold = floor(binary["finite_gain"])
    return {
        "input_contrasts": controls,
        "same_price_controls": matched_energy(),
        "binary_0.30": binary,
        "refined_0.30": gain("0.30", True),
        "refined_0.25": gain("0.25", True),
        "binary_zero_allowance_floor": threshold,
        "eta_edge_threshold_alone": threshold / 55,
        "scope": "Conditional on a common geodesic and entropy calibration. No area data.",
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
