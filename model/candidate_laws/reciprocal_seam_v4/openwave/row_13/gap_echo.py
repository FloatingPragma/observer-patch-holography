"""Closed two-arm work comparison with a calibrated differential meter phase."""

import json
from pathlib import Path

import numpy as np

from . import gap_gradient as q

OUT = Path(__file__).with_suffix(".json")


def echo(g, theta, *, copy=False, matched=False):
    """Left is arm zero. Forward meter rungs are r+9g and r-9g."""
    amp = np.exp(-1j * theta * (0 if matched else 1) * np.array([9 * g, -9 * g]))
    return 0j if copy and g else amp[0].conjugate() * amp[1]


def bounds(values):
    a, b, c, d = np.array(values) / 1e12
    z = (a + b) / 2
    r = np.linalg.norm([a - z, c - z, d - z])
    return z - r, z + r


def report():
    old = json.loads(q.OUT.read_bytes())
    result = {
        "manifest": old["manifest"],
        "phase_denominator": 216,
        "weak_phase_denominator": 720,
        "max_response_error": (27 / 40) ** 7 / 140,
    }
    for side in "NP":
        forward, reverse = old[side]["strokes"][2:4]
        assert forward["spread"] == 10 and forward["shift"] == 9
        assert np.array_equal(forward["mean_shift"], -np.array(reverse["mean_shift"]))
        lo, hi = bounds(forward["mean_shift"])
        error = result["max_response_error"] + 0.3 * 4e-8
        table = []
        for event in forward["minority"]:
            g, rem = divmod(event["stroke_units"][1], 9)
            assert rem == 0
            xy = echo(g, np.pi / 216)
            table.append(dict(slope=g, x=round(xy.real, 12), y=round(xy.imag, 12)))
        result[side] = dict(
            by_minority=table,
            all_attempts_contrast=[0.3 * lo - error, 0.3 * hi + error],
        )
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
