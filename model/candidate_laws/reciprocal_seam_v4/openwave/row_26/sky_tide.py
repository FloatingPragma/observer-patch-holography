"""Two-rim consistency of central entropy, scalar propagation and local free fall."""

import json
from math import atanh, exp, sqrt
from pathlib import Path

from . import sky_tensor

OUT = Path(__file__).with_suffix(".json")


def q(r):
    return sqrt(1 - r * r)


def weight(r):
    return q(r) / r**3


def moment(r):
    return (q(r) / r) ** 3


def clock(r, offset=0.0):
    """Two blank marks at the central tap. The midpoint uses log clock labels."""
    a, b = [0.5 * exp(offset + s * atanh(r)) for s in (-1, 1)]
    return {
        "radius": r,
        "early": a,
        "late": b,
        "stops": [round(sky_tensor.N * (s - 1 / 8)) for s in (a, b)],
    }


def band(u, v):
    if not 0 < u < v < 1:
        raise ValueError("two ordered rims inside the unit horizon")
    left, right = weight(u), weight(v)
    target = 2 * (moment(u) - moment(v))
    slope = (left - right - target) / right
    # Null response solutions are D/M=1−2q²+k/weight.
    k = 2 * (q(u) ** 2 + q(v) ** 2) / (1 / left + 1 / right)
    worst = target / (left + right)

    # Integrate |M|/(r²q³) and bound endpoint errors independently.
    def primitive(r):
        return (2 * r * r - 1) / (r * q(r))

    def end(r):
        return abs(primitive(r)) / r**2

    geometric = end(u) + end(v) + primitive(v) - primitive(u)
    return {
        "inner": clock(u),
        "outer": clock(v),
        "weight_ratio": left / right,
        "positive_offset": -slope,
        "target_per_mass": target,
        "null_at_inner_match": 1 + target / right,
        "null_optimal": [1 - 2 * q(r) ** 2 + k / weight(r) for r in [u, v]],
        "release_error_floor": worst,
        "spatial_error_weight": geometric,
        "joint_error_floor_if_static": target / (left + right + geometric),
        "single_slice_acceleration_of_M": [-6 * q(r) ** 4 / r**2 for r in (u, v)],
    }


def report():
    bands = [band(1 / 4, 1 / 2), band(1 / 4, 3 / 8), band(3 / 8, 1 / 2)]
    tests = []
    for w in (1 / 80, 1 / 160):
        energy = float(sky_tensor.moments(w, 0)[1])
        tests.append(
            dict(
                width=w,
                finite_sign_energy=energy,
                integrated_tail_per_gain=energy * bands[0]["target_per_mass"],
            )
        )
    return dict(
        scope="Inputs are simulated guide energies. All nonzero geometric values are predictions. The zero guide limit is a separate theorem.",
        bands=bands,
        source=tests,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
