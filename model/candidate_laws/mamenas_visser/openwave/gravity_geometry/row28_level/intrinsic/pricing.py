"""Enclose both repair-pricing roots and every admissible whole-screen level."""

import hashlib
import json
from pathlib import Path

from mpmath import iv

HERE = Path(__file__).resolve().parent
RER = HERE.parents[6]
CERT = RER / "model/candidate_laws/interval_echo/openwave/row_28_acceleration/anchor_calibration/rc_load_source_only_certificate.json"
iv.dps = 75


def main():
    data = json.loads(CERT.read_bytes())

    def box(d):
        return iv.mpf([d["lo"], d["hi"]])

    price = box(data["inputs"]["P"])
    coupling = box(data["inputs"]["alpha_U"])
    constant = 6 * iv.pi
    budget = constant / (price * coupling)
    discriminant = iv.sqrt(budget**2 - 4 * constant)
    small = (2 * constant) / (budget + discriminant)
    large = (budget + discriminant) / 2

    def grid(k):
        return iv.log(5 * price / iv.pi) + k * iv.log(4)

    def flow(x):
        return budget - constant / x

    def correction(x):
        return x + constant / x - budget

    low, high = grid(201), grid(202)
    midpoint = (low + high) / 2
    assert small.b < grid(0).a
    assert low.b < large.a and large.b < high.a and midpoint.b < large.a
    for key, value in (("excluded_micro_root", small), ("fixed_point", large)):
        published = box(data[key]["X"])
        assert published.a <= value.b and value.a <= published.b
    assert correction(low).b < 0 < correction(high).a
    for x in (low, high):
        assert midpoint.b < flow(x).a and flow(x).b < high.a
    fair01, fair11 = [(flow(x) - low) / (high - low) for x in (low, high)]
    stationary = fair01 / (fair01 + 1 - fair11)
    values = {
        "price": price,
        "alpha_source": coupling,
        "budget": budget,
        "small_root": small,
        "macro_root": large,
        "x0": grid(0),
        "x201": low,
        "x202": high,
        "continuous_level": (large - grid(0)) / iv.log(4),
        "cost202_excess_logcap": high - large,
        "N202_over_Nroot_minus_one": iv.exp(high - large) - 1,
        "least_budget_increase_for_202": correction(high),
        "relative_budget_increase_for_202": correction(high) / budget,
        "alpha_required_for_202_at_same_price": constant
        / (price * (high + constant / high)),
        "alpha_absolute_difference_from_source": constant
        / (price * (high + constant / high))
        - coupling,
        "budget_surplus_on_201": -correction(low),
        "F201": flow(low),
        "F202": flow(high),
        "midpoint_log_levels": midpoint,
        "stochastic_projection_P202_from201": fair01,
        "stochastic_projection_P202_from202": fair11,
        "stochastic_projection_stationary_P202": stationary,
    }
    # These display strings are for display and replay; the tested inequalities use unrounded intervals.
    return {
        "certificate_sha256": hashlib.sha256(CERT.read_bytes()).hexdigest(),
        "outward_arithmetic_digits": iv.dps,
        "values": {k: str(v) for k, v in values.items()},
        "exact_intersection": [],
        "largest_cost_feasible_level": 201,
        "nearest_log_level": 202,
        "floor_and_ceil_fixed_levels": [201, 202],
    }


if __name__ == "__main__":
    import sys

    result = main()
    path = HERE / "pricing.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_text())
    for name, val in result["values"].items():
        print(f"{name:42s} {val[1:24]}")
