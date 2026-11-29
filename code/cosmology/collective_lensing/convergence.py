"""Recompute independent angular and line-of-sight quadrature refinements."""

import argparse
from hashlib import sha256
import json

import numpy as np

from . import measure


def compare(coarse, fine):
    rows = {}
    for branch in ["frozen", "growth"]:
        predicted = []
        profiled = []
        support = []
        for name, panel in coarse["models"].items():
            a = panel["branches"][branch]
            b = fine["models"][name]["branches"][branch]
            y = np.array(a["mean_calibrated_prediction"])
            z = np.array(b["mean_calibrated_prediction"])
            predicted.append(float(np.max(np.abs(y - z) / z)))
            profiled.append(
                abs(
                    a["free_amplitude_fit"]["covariance_distance"]
                    - b["free_amplitude_fit"]["covariance_distance"]
                )
            )
            support.append(
                abs(
                    a["any_nonnegative_profile_inside_pool"][
                        "covariance_distance_lower"
                    ]
                    - b["any_nonnegative_profile_inside_pool"][
                        "covariance_distance_lower"
                    ]
                )
            )
        rows[branch] = dict(
            max_relative_prediction_change=max(predicted),
            max_profiled_distance_change=max(profiled),
            max_support_bound_change=max(support),
            radius_change_mpc=abs(
                coarse["finite_support_requirement"][branch][
                    "radius_mpc_necessary_at_nominal_joint_95"
                ]
                - fine["finite_support_requirement"][branch][
                    "radius_mpc_necessary_at_nominal_joint_95"
                ]
            ),
        )
    return rows


def run():
    coarse = measure.run(256, 48)
    fine = measure.run(512, 96)
    twice = measure.run(1024, 96)
    return dict(
        sha256={
            str(p.relative_to(measure.ROOT)): sha256(p.read_bytes()).hexdigest()
            for p in [measure.HERE / "convergence.py", measure.HERE / "measure.py"]
        },
        coarse=[256, 48],
        fine=[512, 96],
        comparisons=compare(coarse, fine),
        line_of_sight_refinement=dict(
            coarse=[512, 96], fine=[1024, 96], comparisons=compare(fine, twice)
        ),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = run()
    path = measure.HERE / "convergence.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(json.dumps(out["line_of_sight_refinement"]["comparisons"]))


if __name__ == "__main__":
    main()
