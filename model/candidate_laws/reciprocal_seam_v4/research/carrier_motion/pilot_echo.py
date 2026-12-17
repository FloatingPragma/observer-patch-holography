"""Two proposed optical interpretations at B, with D withheld.

The time at C would calibrate the scale. No photon or fractional horizon
radius is supplied by the signed or port data. All light times are forecasts.
"""

import json
from math import acos, atanh, degrees, sqrt

import numpy as np

from . import pilot_reader as read
from . import pilot_space as space
from .registration import HERE, digest

CUTS = HERE / "inside_overlap.json"


def comparison(c, d):
    ratio = np.linalg.norm(d) / np.linalg.norm(c)
    cosine = c @ d / (np.linalg.norm(d) * np.linalg.norm(c))
    return [float(ratio), float(cosine)]


def growth(s):
    """s is the ratio of independently measured areal radii at 2T and T.

    Return a third radius ratio and the first relay clock rate squared.
    Include the flat limit. Equal intervals are on the central clock.
    """
    if not 1 < s <= 2:
        raise ValueError("No finite stationary shell or flat limit in this family")
    return {
        "r3_over_r1": (1 + s) / (3 - s),
        "first_rate_squared": 2 * (s - 1) / s,
        "r1_over_R_squared": (2 - s) / s,
    }


def predict(beta, cosine):
    """Dimensionless B-clock predictions after identifying areal radii."""
    x = 0.25
    return {
        "radius_ratio": beta,
        "angle_degrees": degrees(acos(cosine)),
        "D_round_trip_in_R_over_c": 2 * atanh(beta * x),
        "time_ratio": atanh(beta * x) / atanh(x),
        "ratio_limits": [atanh(beta * z) / atanh(z) for z in (0.24, 0.26)],
        "C_radius_fraction_at_D_horizon": 1 / beta,
    }


def run():
    tape = read.read()
    sky = json.loads(CUTS.read_bytes())
    assert (
        sky["manifest_sha256"] == tape["manifest_sha256"]
        and sky["aperture"] == read.NAMES
    )
    # B uses only its own signed records for the field. Use the matched
    # B-centred sky cuts only when C and D both lie in their domain.
    b = read.NAMES.index("B")
    u, _, _ = read.recover(
        read.contrasts(np.asarray(tape["calibration"])[:, b], tape["attempts"]), b
    )
    p, _, _ = space.local(u)
    bc, bd = p[[2, 3]] - p[b]
    assert np.array_equal(bd, 2 * bc)
    field = predict(*comparison(bc, bd))
    observed = []
    for valid, delay in zip(sky["B"], sky["cut_delays"][1], strict=True):
        if not {"C", "D"} <= set(valid):
            continue
        delta = np.array(delay)[[2, 3]] - np.array(delay)[1]
        rays = delta - delta.mean(axis=1, keepdims=True)
        observed.append(comparison(*rays))
    beta = sqrt(2 + 2 / sqrt(5))
    assert (
        len(observed) == 3
        and np.max(abs(np.array(observed) - [beta, beta / 2])) < 1e-12
    )
    port = predict(beta, beta / 2)
    gap = field["ratio_limits"][0] - port["ratio_limits"][1]
    assert gap > 0.35
    clocks = json.loads((HERE / "return_words.json").read_bytes())
    assert clocks["sites"] == tape["sites"]
    bc, bd = [clocks["seven_clocks"][k][0] for k in ["BC", "BD"]]
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "cut_sha256": digest(CUTS),
        "input_sha256": digest(read.FILE),
        "receiver": tape["sites"]["B"],
        "positive_cut_results": observed,
        "C_radius_over_R": 0.25,
        "C_round_trip_in_R_over_c": 2 * atanh(0.25),
        "C_interval": [0.24, 0.26],
        "D_from_ports": port,
        "D_from_field": field,
        "disjoint_if_absolute_ratio_error_below": gap / 2,
        "measured_mark_times": [bc, bd],
        "mark_ratio": bd / bc,
        "growth_controls": {
            "flat": growth(2),
            "quarter_horizon": growth(32 / 17),
            "linear_area_forecast": growth(sqrt(2)),
            "linear_area_actual_r3_over_r1": sqrt(3),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
