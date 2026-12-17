"""Three comparator rates determine exchange, detuning and the waiting rate."""

import json
from math import acos, asin, atan, cos, hypot, pi, sin, sqrt, tan
from pathlib import Path

from scipy.optimize import brentq

from ..row_30 import gap_floor, wave
from . import tree_return

OUT = Path(__file__).with_suffix(".json")


def read():
    record = json.loads(wave.OUT.read_text())
    floor = json.loads(gap_floor.OUT.read_text())
    manifest = record["registration"]["manifest_sha256"]
    assert floor["manifest_sha256"] == manifest
    assert floor["receivers"] == record["registration"]["homes"][6:8]
    for field in (0, -1):
        (arm,) = [r for r in record["arms"] if r["field"] == field]
        (trial,) = [
            r
            for r in floor["rows"]
            if (r["tag"], r["other"], r["field"]) == (5, 4, field)
        ]
        assert trial["exterior"] == arm["exterior"]
        assert abs(arm["sharp"][0] - trial["rates"]["sharp4"]) < 1e-12
        yield field, (*arm["sharp"], trial["rates"]["odd4"])


def decode(x, y, z):
    p = 1 - sqrt(x)
    alpha = asin(sqrt(1.5 * z / (p * (1 - p))))
    beta = acos(sqrt(((1 - p * p) ** 2 - y) / (8 * p * (1 - p))) / (1 - p))
    d = beta - 2 * alpha
    w = brentq(lambda t: (1 - (d / t) ** 2) * sin(t) ** 2 - p, d, pi / 2, xtol=1e-15)
    g = sqrt(w**2 - d**2)
    phi = atan(d * tan(w) / w)
    return g, d, 1 + (alpha - phi) / d


def rates(g, d, scale):
    w = hypot(g, d)
    p = (g * sin(w) / w) ** 2
    alpha = atan(d * tan(w) / w) + (scale - 1) * d
    beta = 2 * alpha + d
    return (
        (1 - p) ** 2,
        (1 - p * p) ** 2 - 8 * p * (1 - p) ** 3 * cos(beta) ** 2,
        (2 / 3) * p * (1 - p) * sin(alpha) ** 2,
    )


def replay():
    (field, early), (other, held) = read()
    assert field == 0 and other == -1
    g, d, scale = decode(*early)
    chi = 2 * d / 9
    controls = {str(k): rates(g, d, k) for k in (0, 0.5, 1, 2)}
    release = json.loads(tree_return.FILE.read_text())
    assert release["manifest"] == wave.stream.PIN
    outcomes = []
    for row in release["entries"]:
        forecast = []
        for signed in (chi, -chi):
            forecast.append(
                tree_return.returns(
                    row["degrees"], row["layers"], row["thirds"], g, signed, scale=scale
                )[0]
            )
        outcomes.append(
            {"home": row["home"], "positive": forecast[0], "negative": forecast[1]}
        )
    return {
        "manifest": release["manifest"],
        "receivers": wave.PATH[6:8],
        "columns": ["sharp4", "sharp7", "odd4"],
        "calibration_field": field,
        "inputs": list(early),
        "estimate": {"g": g, "d": d, "abs_chi": chi, "waiting_multiplier": scale},
        "controls": controls,
        "held_field": other,
        "held_prediction": rates(g, d / 3, scale),
        "held": list(held),
        "trees": outcomes,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
