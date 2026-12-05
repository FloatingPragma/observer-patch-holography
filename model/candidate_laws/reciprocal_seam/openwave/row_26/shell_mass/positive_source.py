"""Apply the one-boundary mass bound to the two registered spherical controls."""

from fractions import Fraction as Q
import json
from math import isclose
from pathlib import Path

from ..rim_capacity.acquire import KAPPA
from .radial import compare

HERE = Path(__file__).resolve().parent


def verify():
    reference = json.loads((HERE / "readings.json").read_text())
    stress = json.loads(
        (HERE.parent / "instrumented_survey/ordinary-stress.json").read_text()
    )
    if (
        reference["manifests"] != stress["manifests"]
        or reference["source"]["cuts"][0]["region"] != stress["source"]
    ):
        raise ValueError("Different releases for the source and boundary")
    gate = compare()
    a, b = gate["reference_radius"], gate["held_radius"]
    if not 0 < b < a:
        raise ValueError("The matched ball did not contract")
    k = (
        1 / 32
    )  # Common compactness ceiling, checked independently on both controls below.
    floor = (2 / 3) * (a - b) * (a * a + a * b + b * b) / (b * b) * (1 - k) ** 1.5
    ordinary_core, ordinary_mass = gate["reference_core"], gate["reference_mass"]
    if 2 * ordinary_mass / ordinary_core > k:
        raise ValueError("Reference compactness exceeds the survey ceiling")
    controls = []
    for case in gate["cases"]:
        core, mass = case["core_radius"], case["mass_length"]
        if 2 * mass / core > k or not isclose(
            case["matched_volume"], gate["matched_volume"], abs_tol=2e-10, rel_tol=0
        ):
            raise ValueError(
                "Control violates the common compactness or matched volume"
            )

        # Both cores have constant density. Between successive break radii
        # the mass difference is affine in r^3, so testing endpoints is exact
        # for the profile ordering in this family.
        def enclosed(radius, extent, total):
            return total * min(1.0, (radius / extent) ** 3)

        breaks = sorted({0.0, core, ordinary_core, b})
        profile = [
            enclosed(r, core, mass) - enclosed(r, ordinary_core, ordinary_mass)
            for r in breaks
        ]
        increases_only = all(lo <= hi for lo, hi in zip(profile, profile[1:]))
        contrast = mass - ordinary_mass
        if increases_only and contrast < floor:
            raise ValueError("Positive shell control missed its exterior mass floor")
        controls.append(
            dict(
                name=case["construction"],
                increments_never_decrease=increases_only,
                exterior_mass_length_change=contrast,
                largest_enclosed_change=max(profile),
            )
        )
    if [c["increments_never_decrease"] for c in controls] != [False, True]:
        raise ValueError(
            "Redistributed and positive-source controls were not distinguished"
        )
    gain = Q(KAPPA)
    if gain != 8 or gain + Q(1, 10) != Q(stress["ordinary_single_bond_contrast"]):
        raise ValueError("Unexpected load-contrast gain")
    change = Q(25, 44) - Q(6, 11)
    increments = [
        change * (gain * Q(load) + Q(odd))
        for load, odd, field in stress["per_unit_agreement"]
    ]
    if sorted(increments) != [Q(0)] * 9 + [Q(27, 880)] * 3 or any(
        Q(field) for _, _, field in stress["per_unit_agreement"]
    ):
        raise ValueError("A positive or negative bond record was missed")
    if sum(increments) != Q(
        stress["paired_current_transfer"]["measured_material_energy_change"]
    ):
        raise ValueError("The source meter disagrees with the complete bond sum")
    return dict(
        manifests=stress["manifests"],
        material_gain=str(gain),
        local_energy_increases=[
            {"seam": e, "change": str(value)}
            for e, value in zip(
                stress["incident_and_crossing_bonds"], increments, strict=True
            )
            if value
        ],
        unchanged_bonds=increments.count(0),
        energy_sum=str(sum(increments)),
        control_compactness_ceiling=k,
        positive_source_mass_length_floor=floor,
        controls=controls,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
