"""Calibrate the contact clocks before reconstructing the comparison distances."""

import json
from itertools import pairwise

import numpy as np
from scipy.linalg import expm

from ... import dynamics as v5
from . import compare as c

C, A1, F1, T = c.ROUTES["via_A1"]
_, A2, F2, _ = c.ROUTES["via_A2"]
RING = (C, A1, F1, T, F2, A2)
SEVENTH = 1597151106
PLAN = "5702640e489b637e33443beea28e79eaebea17dc08a177f07a14d420b1498b77"


def paths():
    # Each route is an isolated path, including when using the two ends in reverse.
    twice = RING * 2
    for k in range(6):
        yield twice[k : k + 4]
    for key in ("via_A1", "via_A2"):
        yield (SEVENTH, *c.ROUTES[key])


def chain(path):
    source = json.loads((c.RUN / "catalogue/central.json").read_bytes())
    depth = {tuple(r["owners"]): r["depth"] for r in source}
    pairs = [tuple(sorted(e)) for e in pairwise(path)]
    order = [depth[p] for p in pairs]
    assert min(order) > 0
    return [(i, i + 1) for i in sorted(range(len(pairs)), key=order.__getitem__)]


def study(path, sender, tag, field=0, *, ordered_edges=None):
    edges = chain(path) if ordered_edges is None else ordered_edges
    n = len(path)
    word = [1] * n
    word[sender] = tag
    start = v5.primary(word, edges, [field] * len(edges))
    [(arms, weight)] = start.items()
    assert arms[:2] == (tuple(word), (field,) * len(edges)) and weight == 1
    sector = v5.Sector(edges, dict(enumerate(word)), arms[1])
    layers = sector.layers
    period = len(layers)
    steps = [expm(-1j * sector._generator(k)) for k in layers]
    ticks = [np.eye(n)]
    for k in range(period * max(13, n + 1)):
        ticks.append(steps[k % period] @ ticks[-1])
    outward = next(
        t for t, k in enumerate(layers, 1) if any(sender in edges[h] for h in k)
    )
    if tag == 2:
        return [float(abs(u[0, 0]) ** 2) for u in ticks]
    readings = []
    for mirror in range(n):
        if sender == mirror:
            continue
        k = next(i for i, w in enumerate(sector.words) if w[mirror] == tag)
        f = next(t for t, u in enumerate(ticks) if abs(u[k, 0]) ** 2 > 1e-10)
        change = []
        yes = []
        for u in ticks[f:]:
            p = (u @ ticks[f].conj().T)[0, k] * ticks[f][k, 0]
            change.append(
                float(abs(p) ** 2 + abs(u[0, 0] - p) ** 2 - abs(u[0, 0]) ** 2)
            )
            yes.append(float(abs(p) ** 2))
        earliest = next(t for t, p in enumerate(yes) if p > 1e-10)
        m = next((t for t, v in enumerate(change) if abs(v) > 1e-10), None)
        readings.append(
            {
                "mirror": path[mirror],
                "mark": f,
                "joint_first": f + earliest,
                "joint_probability": yes[earliest],
                "response_first": f + m if m is not None else None,
                "contrast_at_joint": change[earliest],
                "visits": (f + earliest - outward) / period,
            }
        )
    return {
        "sites": path,
        "sender": path[sender],
        "period": period,
        "first": outward,
        "results": readings,
    }


def report():
    c.registration()
    assert c.digest(c.HERE / "RETURN_PLAN.md") == PLAN
    rows = []
    for path in paths():
        for sender in (0, len(path) - 1):
            row = study(path, sender, 5)
            pilot = study(path, sender, 2)
            rows.append({**row, "pilot": pilot})
    return {"manifest": c.PIN, "plan": PLAN, "panels": rows}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
