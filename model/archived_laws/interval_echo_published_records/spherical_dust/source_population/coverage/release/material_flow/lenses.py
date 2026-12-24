"""Compare the complete native energy budget with the four weak-lensing stacks."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from cosmology.rar_deep_regime.compensation import measure as aperture

HERE = Path(__file__).resolve().parent
FACTOR = Q(1001, 999)


def run():
    ordinary_path = HERE.parent / "packing.json"
    observed_path = aperture.HERE / "inputs.json"
    baseline_path = aperture.HERE / "pressure_budget/results.json"
    packed = json.loads(ordinary_path.read_bytes())["spectral_capacity"]
    cases = {
        "universal_fixed_inventory": Q(792, 455),
        "measured_two_double_reference": Q(packed["one"]["maximum_ratio"]),
        "measured_38_pair_reference": Q(packed["array"]["maximum_ratio"]),
    }
    observed = json.loads(observed_path.read_bytes())["mistele_all"]["outer"]
    baseline = json.loads(baseline_path.read_bytes())
    out = {}
    for label, sigma in (
        ("two_systematic_double_baryons", 2),
        ("bonferroni_four_normal_95_double_baryons", 2.2414027276),
    ):
        stack = []
        for i, (log_mass, read) in enumerate(
            zip(aperture.LOG_BARYON_UPPER, observed["v_stat_syst_kms"], strict=True)
        ):
            v, stat, system = read
            v2 = max(0, v * v - 2 * v * (sigma * stat + system))
            light = observed["radius_kpc"] / 1000 * v2 / aperture.G
            baryons = 2 * 10 ** float(log_mass)
            total = light / (float(FACTOR) * baryons)
            assert (
                abs(
                    total
                    - 1
                    - baseline["cases"][label]["additional_mass_over_baryons"][i]
                )
                < 1e-11
            )
            ceilings = {}
            for name, cap in cases.items():
                maximum = float(cap) * baryons
                missing = light / float(FACTOR) - maximum
                assert missing > 0
                ceilings[name] = dict(
                    maximum_native_mass_msun=maximum,
                    maximum_lensing_mass_msun=float(FACTOR) * maximum,
                    maximum_lensing_speed_kms=sqrt(
                        float(FACTOR)
                        * maximum
                        * aperture.G
                        * 1000
                        / observed["radius_kpc"]
                    ),
                    minimum_additional_mass_msun=missing,
                    required_inventory_multiplier=total / float(cap),
                    required_multiplier_after_25_percent_optical_reduction=0.75
                    * total
                    / float(cap),
                )
            stack.append(
                dict(
                    log10_catalogue_baryon_upper=float(log_mass),
                    doubled_baryons_msun=baryons,
                    measured_velocity_stat_systematic_kms=read,
                    lower_lensing_mass_msun=light,
                    minimum_total_mass_over_allowed_baryons=total,
                    ceilings=ceilings,
                )
            )
        out[label] = stack
    return dict(
        input_sha256={
            p.name
            if p == ordinary_path
            else p.relative_to(aperture.HERE).as_posix(): sha256(
                p.read_bytes()
            ).hexdigest()
            for p in (ordinary_path, observed_path, baseline_path)
        },
        radius_kpc=observed["radius_kpc"],
        Mpc_G=aperture.G,
        exterior_weak_limits=[0.001, 0.001],
        optical_mass_multiplier=str(FACTOR),
        mass_storage_bounds={k: str(v) for k, v in cases.items()},
        cases=out,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = run()
    path = HERE / "lenses.json"
    if args.write:
        path.write_text(json.dumps(output, indent=1) + "\n")
    else:
        assert output == json.loads(path.read_bytes())
    for name, rows in output["cases"].items():
        print(
            name,
            [
                round(
                    r["ceilings"]["universal_fixed_inventory"][
                        "required_inventory_multiplier"
                    ],
                    4,
                )
                for r in rows
            ],
            [
                round(
                    r["ceilings"]["measured_two_double_reference"][
                        "required_inventory_multiplier"
                    ],
                    4,
                )
                for r in rows
            ],
        )
