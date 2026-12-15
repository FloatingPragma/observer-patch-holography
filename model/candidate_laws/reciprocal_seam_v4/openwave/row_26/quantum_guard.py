"""A coherent measurement bound for the electric strip of the isotropic plateau."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import area_covariance as a

OUT = Path(__file__).with_suffix(".json")
TARGET = 4 * pi**2 / 15
SUPREMUM = 35 * pi**4 / 768


def information(mass, mean):
    """Three independent axes. Divide by the eighth power of the ball radius."""
    n = np.asarray(mean)
    m = np.asarray(mass)
    d = n[:, None] + n[None, :] + 2 * n[:, None] * n[None, :]
    ordinary = (2 / 3) * (m @ ((1 / d) @ m))
    anomalous = (2 / 3) * (m @ ((1 / (1 + d)) @ m))
    return float(ordinary), float(anomalous)


def report():
    variance, _ = a.guard()
    rows = []
    for split in (1, 2, 4):
        m, n, _ = a.bins(split)
        ordinary, anomalous = information(m, n)
        entropy, cap = a.coefficients(split)
        total = ordinary + anomalous
        rows.append(
            {
                "modes_per_axis": len(n),
                "number_record": round(cap, 11),
                "transfer": round(ordinary, 11),
                "pair": round(anomalous, 11),
                "total": round(total, 11),
                "rms_for_capped_slope": round(entropy / sqrt(total), 11),
            }
        )
    return {
        "scope": "effective electric strips, one copy, right slope in squared amplitude at zero",
        "information_unit": "radius to the eighth power",
        "mode_checks": rows,
        "all_strips_upper": round(SUPREMUM, 12),
        "calibration_slope_per_R4": round(TARGET, 12),
        "rms_required": round(TARGET / sqrt(SUPREMUM), 12),
        "six_owner_sha256": a.SHA,
        "example_variance": round(variance, 12),
        "example_max_slope_per_R4": round(sqrt(variance * SUPREMUM), 12),
        "example_fraction_upper": round(sqrt(variance * SUPREMUM) / TARGET, 12),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
