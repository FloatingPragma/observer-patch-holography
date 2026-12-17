"""Conditional support bound for Q using the independently recovered material metric."""

import json
from fractions import Fraction as F
from math import log, pi

import numpy as np
import sympy as sy

from ...openwave.row_26 import q_radius
from .rail_motion import LABELS, prefix, read
from .rail_pool import exact
from .registration import HERE, digest

GRID = 10**6


def ceiling(d2):
    """Rational upper endpoint for every distance over Q(sqrt(5))."""
    n = int(float(sy.sqrt(d2)) * GRID) + 1
    assert sy.simplify(sy.Integer(n) ** 2 - GRID**2 * d2).is_nonnegative
    return n


def assign(rows, charges):
    """A coupling of the two negative totals with positive face totals."""
    capacity = -charges[0]
    left = {}
    cost = 0
    for k in sorted(rows, key=lambda i: rows[i][0] - rows[i][1]):
        take = min(charges[k], capacity)
        left[k] = [take, charges[k] - take]
        cost += sum(x * y for x, y in zip(left[k], rows[k], strict=True))
        capacity -= take
    assert not capacity and sum(r[1] for r in left.values()) == -charges[1]
    return left, F(cost, GRID)


def make():
    origin, sender, _, _, weights = q_radius.survey()
    ref = json.loads(q_radius.OUT.read_bytes())
    source = read("rail_pool")
    assert source["source"]["manifest_sha256"] == origin == ref["manifest"]
    assert ref["sender"] == sender == 3
    assert all(x == int(x) for x in weights)
    m = {i: int(x) for i, x in enumerate(weights) if x}
    assert {str(i): str(k) for i, k in m.items()} == ref["slope_times_8748"]
    assert sum(m.values()) == 0 and [i for i in m if m[i] < 0] == [0, 1]
    p, h, _, _ = q_radius.q.apparatus()
    ids = [h[k] for k in LABELS]
    assert ids == read("rail_signals")["guide"]
    faces = {i: [ids.index(j) for j, _ in p.chart.boundary[i] if j in ids] for i in m}
    assert [i for i, row in faces.items() if not row] == [12]
    supports = {i: row or list(range(11)) for i, row in faces.items()}
    a, b = source["arms"].values()
    assert a["gram"] == b["gram"]
    change = read("rail_reroot")
    assert all(
        [head for head, tail in v["ports"]] == a["recovered"]
        for v in change["arms"].values()
    )
    steps = -exact(np.array(source["probes"])[a["recovered"]]) / 2
    coords = sy.Matrix(-prefix(change["edges"])) * steps
    G = (coords * coords.T).applyfunc(sy.expand)
    assert [list(map(str, G.row(i))) for i in range(11)] == a["gram"]
    lengths = {}
    for j in range(11):
        for k in range(11):
            d = (G[j, j] + G[k, k] - 2 * G[j, k]).expand()
            lengths[j, k] = ceiling(d) if j != k else 0
            assert sy.simplify(18 * (1 + sy.sqrt(5) / 5) - d).is_nonnegative
    assert max(lengths.values()) == lengths[0, 6]
    dist = {
        i: [
            max(lengths[u, v] for u in supports[i] for v in supports[j]) for j in (0, 1)
        ]
        for i, x in m.items()
        if x > 0
    }
    coupling, cost = assign(dist, m)
    assert cost < F(254234, 1000)
    # Lower bound on log 2 via 2 atanh(1/3). Use pi < 355/113.
    low = F(8748 * 113, 355) * sum(
        F(1, (2 * i + 1) * 3 ** (2 * i + 1)) for i in range(12)
    )
    assert low > F(965059, 1000)
    need = 8748 * log(2) / (2 * pi)
    return {
        "scope": "2a to 2b. A necessary inequality for a static unit-action, unit-Lipschitz signed profile on the flat material chart. Supports and scale transfer are hypotheses.",
        "manifest_sha256": origin,
        "inputs": {
            f.name: digest(f)
            for f in (
                q_radius.OUT,
                q_radius.q.OUT,
                HERE / "rail_pool.json",
                HERE / "rail_reroot.json",
            )
        },
        "numerators": m,
        "support_vertices": {
            i: "".join(LABELS[j] for j in row) for i, row in faces.items()
        },
        "unattached_rule": "Face 12 may use the entire convex hull.",
        "max_pair_distance_upper_millionths": dist,
        "negative_faces": [0, 1],
        "coupling": coupling,
        "transport_upper": str(cost),
        "demand_lower": str(low),
        "diameter": float(sy.sqrt(18 * (1 + sy.sqrt(5) / 5))),
        "minimum_step_over_cN": float(low / cost),
        "common_extra_radius_if_unit_step": float((low - cost) / 132),
        "extra_distance_only_face_12_if_unit_step": float((low - cost) / 4),
        "dimensionless_demand": need,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
