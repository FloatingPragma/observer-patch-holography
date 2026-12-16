"""Infer a projected ruler using only signed field responses and colour counts."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import guide_scale as guide

OUT = Path(__file__).with_suffix(".json")
IN = OUT.with_name("spoke_trial.json")
EPS = F(1, 5000)


def square(hits, n):
    idle, mixed = (F(2 * count, n) - 1 for count in hits)
    assert idle > EPS

    def d(r, y):
        return (9 - 15 * y / r) / 4

    box = [d(idle + x, mixed + y) for x, y in product((-EPS, EPS), repeat=2)]
    return d(idle, mixed), (min(box), max(box))


def gap(i, j, a):
    # Same signs. Each height squared is bounded below by min(d_i,d_j)-a.
    lo = min(i[0], j[0]) - a
    if lo <= 0:
        raise ValueError("need a positive height margin")
    return max(i[1] - j[0], j[1] - i[0]) ** 2 / (4 * lo)


def train(box):
    # No 35 input. Every interval operation here is rational.
    bounds = []
    for i in "35":
        lo, hi = box[i + "X"]
        err = gap(box["4" + i], box["4X"], hi / 3)
        bounds.append(((lo - err) / 3, hi / 3))
    low = max(b[0] for b in bounds)
    high = min(b[1] for b in bounds)
    if low > high:
        raise ValueError("incompatible projected scales")
    return (low, high), (3 * low, 3 * high + gap(box["43"], box["45"], high))


def diagnostic(d, field):
    g = np.diag([float(d["4" + i]) for i in "35X"])
    for i, j, pair in [(0, 1, "35"), (0, 2, "3X"), (1, 2, "5X")]:
        g[i, j] = g[j, i] = (g[i, i] + g[j, j] - float(d[pair])) / 2
    v = g.sum(axis=1)
    height = v / np.sqrt(v.sum())
    projected = g - np.outer(height, height)
    scale = np.trace(projected) / np.trace(field)
    return dict(
        scale=scale,
        heights=height.tolist(),
        max_entry_residual=np.max(abs(projected - scale * field)),
    )


def report():
    raw = json.loads(IN.read_text())
    field = json.loads(guide.OUT.read_text())
    patch = field["entries"]["1235"]
    assert raw["manifest"] == field["manifest"]
    assert all(raw["names"][i] == patch["owners"][int(i) - 1] for i in "345")
    hub = np.array(patch["self_numerators"][3])
    gram = hub / hub[0, 0]
    assert np.array_equal(2 * gram, 3 * np.eye(3) - 1)
    taps = {(x, y): np.array(z).reshape(3, 3) for x, y, *z in patch["taps"]}
    counts, _, _ = guide.recover(patch["owners"], taps)
    planar = guide.squares(counts, hub)
    readings = raw["hits_idle_mixed"]
    results = {}
    for label, rev in [("forward", False), ("reverse", True)]:
        obs, box = {}, {}
        for k in ["43", "45", "4X", "3X", "5X"]:
            obs[k], box[k] = square(readings[k[::-1] if rev else k], raw["shots"])
        scale, pred = train(box)
        obs["35"], box["35"] = square(readings["53" if rev else "35"], raw["shots"])
        # With unit arms and a common height, each tip square is exactly 3a.
        assert all(box["4" + i][0] <= 1 <= box["4" + i][1] for i in "35X")
        uniform = (
            max(box[k][0] / 3 for k in ["35", "3X", "5X"]),
            min(box[k][1] / 3 for k in ["35", "3X", "5X"]),
        )
        results[label] = dict(
            scale_before_35=scale,
            pred_35=pred,
            seen_35=obs["35"],
            box_35=box["35"],
            unit_arm_scale=uniform,
            **diagnostic(obs, gram),
        )
    raw_x = raw["X3_mixed_half_then_reversed"]
    control = square([readings["X3"][0], raw_x[2]], raw["shots"])
    lo = max(r["unit_arm_scale"][0] for r in results.values())
    hi = min(r["unit_arm_scale"][1] for r in results.values())
    assert 0 < lo < hi < 1

    def band(pair):
        side = abs(int(pair[0]) - int(pair[1])) % 2
        return [s * planar[pair] + (1 - s) * side for s in (lo, hi)]

    result = dict(
        manifest=raw["manifest"],
        entry=1235,
        arm_order="35X",
        **results,
        reversed_X3=control,
        common_unit_arm_scale=(lo, hi),
        forecast={k: band(k) for k in ("13", "25", "14", "15", "16")},
    )
    return json.loads(json.dumps(result, default=float))


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
