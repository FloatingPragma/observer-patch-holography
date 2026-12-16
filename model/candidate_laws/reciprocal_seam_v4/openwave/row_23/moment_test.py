"""Dimensionless spin comparison on the supplied internal-charge guide."""

import json
from math import log, sqrt
from pathlib import Path

from ...research.internal_charge import loop
from ...research.internal_charge.contacts import Release, rates
from ...research.internal_charge.read import motion
from ...research.internal_charge.tree import Tree

OUT = Path(__file__).with_suffix(".json")
# CODATA 2022, magnitude and one standard uncertainty, comparison only.
G_E = (2.00231930436092, 0.00000000000036)
RISK = 0.01
FLOOR = 1e-10


def radius(n):
    return sqrt(log(8 / RISK) / (2 * n)) + FLOOR


def report():
    tree = Tree()
    moving = rates(Release(tree, full=True))
    speed = motion(moving)["speed"]
    phase = loop.settings(tree)
    angle = loop.infer_angle(loop.survey(phase, 0), 0)
    exposed = loop.response(Release(tree, full=True, phase=phase), 0)
    control = loop.response(Release(tree, full=True, phase=phase, polar=False), 0)

    def interval(error):
        return loop.ratio(exposed, speed, angle, error)

    # A sample box around frequencies within one radius of the true
    # probabilities is contained in the box of twice that radius.
    return {
        "codata_2022_abs_g_e_and_uncertainty": G_E,
        "unexposed_counts_1_2": moving.tolist(),
        "speed_fit": speed,
        "surveyed_angle": angle,
        "exposed_minus_plus_counts_1_2": exposed.tolist(),
        "ratio": interval(FLOOR),
        "no_polarization_ratio": loop.ratio(control, speed, angle, FLOOR),
        "simulated_fixed_calibration": loop.sample(exposed, speed, angle, risk=RISK),
        "ideal_center": {str(n): interval(radius(n)) for n in (42_540_000, 42_550_000)},
        "sampling_envelope": {
            str(n): interval(2 * radius(n)) for n in (170_170_000, 170_180_000)
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
