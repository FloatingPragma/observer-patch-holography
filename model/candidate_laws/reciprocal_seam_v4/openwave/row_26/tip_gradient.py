"""Directional and midpoint calibrations in a uniform static blank."""

from collections import Counter
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import radar_clock as r
from ..row_27 import guide_scale

OUT = Path(__file__).with_suffix(".json")
MU = sum(w * r.POINTS[k] for w, k in zip(r.TIPS, r.CLOCKS, strict=True))
LENGTH = sqrt(MU @ r.G @ MU)
DIRECTION = MU / LENGTH
# Supplied test clock fields n(x)=linear.x + sum_i diagonal_i x_i^2
# on the 21 axis only. Elsewhere we need just the linear part at 2.
CALIBRATIONS = {
    "motion": ([0, 0, 0], 0),
    "de_sitter": ([0, 0, 0], -0.5),
    "hidden": ([1, 1, 1], 1),
    "anisotropic": ([0.2, -0.6, 0.7], 0.2),
}


def chart():
    """Walk all enrolled shared-slot links within the saved 1235 extract."""
    raw = json.loads(guide_scale.OUT.read_bytes())
    rows = {row[0]: row for row in raw["rows"]["1235"]}
    bank = {
        p: sign * axis
        for sign, ports in zip((1, -1), guide_scale.AXES, strict=True)
        for p, axis in zip(ports, np.eye(3, dtype=int), strict=True)
    }
    home = next(i for i, v in rows.items() if v[1] == r.sr.points()["2"][0])
    pos = {home: np.zeros(3, dtype=int)}
    todo = [home]
    edges = set()
    while todo:
        i = todo.pop()
        row = rows[i]
        for p, j, back, field in zip(
            row[3:6], row[6:9], row[9:12], row[12:15], strict=True
        ):
            if j not in rows or field == -128:
                continue
            other = rows[j]
            assert other[6 + back] == i and other[12 + back] == -field
            assert np.array_equal(bank[other[3 + back]], -bank[p])
            edges.add(tuple(sorted((i, j))))
            x = pos[i] + bank[p]
            if j not in pos:
                pos[j] = x
                todo.append(j)
            assert np.array_equal(pos[j], x)
    assert len(rows) == len(pos)
    return raw["manifest"], {rows[i][1]: v for i, v in pos.items()}, len(edges)


def directional(tips, gradient):
    """Input along the G-unit direction, positive with increasing lapse."""
    return float(r.TIPS @ [tips[k] for k in r.CLOCKS] - LENGTH * gradient)


def midpoint(tips, rate):
    return float(r.ONE @ ([tips[k] for k in "13456XYW"] + [2 * tips["1"] - 4 * rate]))


def report():
    manifest, positions, links = chart()
    controls = {}
    for name, case in r.cases().items():
        linear, q21 = CALIBRATIONS[name]
        g = float(DIRECTION @ linear)
        mid = float(r.POINTS["1"] @ linear / 2 + q21 / 4)
        tips = case["clocks"]
        laps = {
            "gradient": directional(tips, g),
            "midpoint": midpoint(tips, mid),
            "endpoint_average": midpoint(tips, tips["1"] / 2),
        }
        controls[name] = {
            "directional_rate": g,
            "midpoint_rate": mid,
            "laplacian": laps,
            "area": {
                k: 2 * pi * (4 * v - case["optical"]) / 15 for k, v in laps.items()
            },
            "reference_area": case["area"],
        }
    return {
        "manifest": manifest,
        "enrolled_links": links,
        "layers": dict(Counter(str(x.sum()) for x in positions.values())),
        "mu": MU.tolist(),
        "norm": LENGTH,
        "unit_direction": DIRECTION.tolist(),
        "supplied_controls": controls,
        "independent_clock_record": None,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
