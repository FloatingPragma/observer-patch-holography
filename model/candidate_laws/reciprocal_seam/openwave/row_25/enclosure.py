"""Check the before-and-after energy balance for the normalized ball kernel."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from ..row_02.cap_energy import cap, infer, require


def compare(parent, products, radii):
    differences = [cap(products, r) - cap(parent, r) for r in radii]
    r1, r2, r3 = radii
    energy_change, moment_change = infer((r1, differences[0]), (r2, differences[1]))
    prediction = (r3**2 * energy_change - moment_change) / r3
    return {
        "radius_times_difference": [str(r * d) for r, d in zip(radii, differences, strict=True)],
        "energy_change_inferred_at_first_two": str(energy_change),
        "change_in_second_moment_inferred_at_first_two": str(moment_change),
        "third_difference_predicted": str(prediction),
        "third_difference_direct": str(differences[2]),
        "third_direct_minus_predicted": str(differences[2] - prediction),
    }


def run():
    # Each entry gives the radial position and total energy of a deposit.
    # These are exact meter calibrators, with no particle or spin assignments.
    radii = tuple(map(F, (2, 3, 5)))
    parent = [(F(0), F(7))]
    contained = [(F(0), F(4)), (F(1), F(2)), (F(3, 2), F(1))]
    crossed = [*contained[:2], (F(4), F(1))]
    for profile in (contained, crossed):
        require(sum(e for _, e in profile) == parent[0][1], "Total energy changed")
    inside = compare(parent, contained, radii)
    outside = compare(parent, crossed, radii)
    require(inside["radius_times_difference"] == ["-17/4"] * 3
            and inside["energy_change_inferred_at_first_two"] == "0",
            "A covered redistribution failed the constant-product prediction")
    require(outside["energy_change_inferred_at_first_two"] == "-1"
            and outside["third_direct_minus_predicted"] == "9/5",
            "The held-out enclosing radius missed a crossing")
    return {
        "scope": "Exact calibration of the conditional finite energy kernel. No neutron, physical cap measurement or gravitational readout is assigned to these deposits.",
        "units": "Radius in L, integrated excess energy in hbar*c/L. The difference at each radius is the after-minus-before change in the calibrated modular expectation divided by pi.",
        "radii": list(map(str, radii)),
        "deposits_radius_energy": {arm: [[str(r), str(e)] for r, e in profile]
                                   for arm, profile in (("before", parent), ("contained", contained), ("crossed", crossed))},
        "contained": inside, "one_unit_crossed_the_inner_two_radii": outside,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    result = run()
    if parser.parse_args().verify:
        receipt = Path(__file__).with_name("enclosure.json")
        require(result == json.loads(receipt.read_text()), "Different enclosure receipt")
        print("Verified the enclosed-energy prediction and the boundary-crossing control.")
    else:
        print(json.dumps(result, indent=2))
