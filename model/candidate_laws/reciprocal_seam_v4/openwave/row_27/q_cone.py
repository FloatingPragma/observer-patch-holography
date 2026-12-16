"""Reciprocal phase tests bound the spatial support of one proposed bulk source."""

import json
from fractions import Fraction as F
from math import log, pi
from pathlib import Path

from ..row_26 import q_action as qa
from ..row_26 import q_radius as qr

OUT = Path(__file__).with_suffix(".json")


def measure(g, edges, initial):
    """Difference of first means under two signs of a phase pulse."""
    rows = []
    for a, b in edges:
        readings = []
        for s in (-qa.PHASE, qa.PHASE):
            z = [F()] * len(g.area)
            for edge, sign in (((a, b), -1), ((b, a), 1)):
                j = g.index[edge]
                z[j] += sign * 18 * s / (3 * g.area[j])
            e, _ = qr.q.fb.step(g, (initial, z))
            readings.append([e[d] for d in edges])
        rows.append([x - y for x, y in zip(*readings, strict=True)])
    return rows


def paths(edges, delta):
    n = len(edges)
    steps = [[n] * n for _ in edges]
    for i, u in enumerate(edges):
        steps[i][i] = 0
        for j, v in enumerate(edges):
            if set(u).isdisjoint(v) and delta[i][j] and delta[j][i]:
                steps[i][j] = 1
    for k in range(n):
        for left in steps:
            for j, t in enumerate(steps[k]):
                left[j] = min(left[j], left[k] + t)
    return steps


def report():
    pin, _, _, _, m = qr.survey()
    p, h, panel, indices = qr.q.apparatus()
    g = p.chart
    rims = {
        i: sorted(tuple(sorted(d)) for d in g.boundary[i]) for i, x in enumerate(m) if x
    }
    edges = sorted({d for rim in rims.values() for d in rim})
    f = {i: [edges.index(d) for d in rim] for i, rim in rims.items()}
    # The response difference is independent of the closure by linearity.
    e = qr.q.sharp(h, panel, indices[0], False)
    delta = measure(g, edges, e)
    assert all(
        delta[i][j] == delta[j][i] for i in range(len(edges)) for j in range(len(edges))
    )
    steps = paths(edges, delta)
    maximum = max(max(r) for r in steps)
    assert maximum < len(edges)
    # Couple the two losses to the gains in order of relative path costs.
    neg = [i for i in f if m[i] < 0]
    assert neg == [0, 1]
    bounds = {
        i: [max(steps[a][b] for a in f[i] for b in f[j]) for j in neg]
        for i in f
        if m[i] > 0
    }
    left = -m[0]
    assignments = {}
    for i in sorted(bounds, key=lambda j: bounds[j][0] - bounds[j][1]):
        sent = min(m[i], left)
        assignments[i] = [sent, m[i] - sent]
        left -= sent
    assert left == 0 and sum(v[1] for v in assignments.values()) == -m[1]
    cost = sum(
        sum(x * y for x, y in zip(bounds[i], a, strict=True))
        for i, a in assignments.items()
    )
    positive = sum(x for x in m if x > 0)
    demand = 8748 * log(2) / (2 * pi)
    return {
        "manifest": pin,
        "links": edges,
        "rims": f,
        "phase": qa.PHASE,
        "signed_mean_differences": delta,
        "disjoint_reciprocal_pairs": sum(row.count(1) for row in steps) // 2,
        "max_steps": maximum,
        "max_steps_by_gain_to_0_1": bounds,
        "mass_from_0_1": assignments,
        "transport_cost": cost,
        "maximum_point_slope": float(2 * pi * cost / 8748),
        "required_delay_if_pointlike": float(demand / cost),
        "required_extension_for_unit_duration": float((demand - cost) / (2 * positive)),
        "required_equal_radii_for_unit_duration": float(
            (demand - cost) / (2 * positive + 2 * cost)
        ),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
