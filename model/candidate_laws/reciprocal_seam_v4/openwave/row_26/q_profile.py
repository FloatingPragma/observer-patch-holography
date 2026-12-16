"""Complete first-field-write ledger of the four Q branches."""

import json
from fractions import Fraction as F
from pathlib import Path

from . import face_balance as fb
from . import q_overlap as run

OUT = Path(__file__).with_suffix(".json")
BASE = 1597170000


def dart(d):
    return f"{d[0] - BASE}/{d[1] - BASE}"


def packed(scale, values):
    out = [scale * x for x in values]
    assert all(x.denominator == 1 for x in out)
    return list(map(int, out))


def profile(g, deltas, f):
    """Signed shell sums and sharp bounds for decreasing weights in [0,1]."""
    near = {g.index[d[::-1]] for d in g.boundary[f]}
    reach = {g.index[d[::-1]] for i in near for d in g.boundary[i]}
    assert all(not y or i == f or i in near | reach for i, y in enumerate(deltas))
    a, b = deltas[f], sum(deltas[i] for i in near)
    assert sum(deltas) == 0
    return {"shells": [a, b, -a - b], "bounds": [min(0, a, a + b), max(0, a, a + b)]}


def report():
    p, h, s, order = run.setup()
    g = p.chart
    q = tuple(p.reg["panels"]["Q"]["tap"])
    bk = h["B"], h["K"]
    centres = {"Q": q[::-1], "BK": bk, "KB": bk[::-1]}
    seen = {g.index[d] for d in centres.values()}
    for _ in range(2):
        seen.update({g.face(b, a) for j in seen for a, b in g.boundary[j]})
    initial = [(run.launch(h, s, j), [F()] * len(g.area)) for j in order]
    # Every nonzero initial edge must have both incident faces. Only
    # their boundaries can change. Include the twins for energy accounting.
    source = {g.index[d] for e, z in initial for d, x in e.items() if x}
    collar = source | {g.index[d[::-1]] for f in source for d in g.boundary[f]}
    assert all(d[::-1] in g.index for f in collar for d in g.boundary[f])
    final = [fb.step(g, start) for start in initial]
    names = [dart(min(bd)) for bd in g.boundary]
    deltas = [0] * len(names)
    balances = [[0] * 4 for _ in names]
    faces = {}
    for i in sorted(collar, key=names.__getitem__):
        bd = g.boundary[i]
        a = g.area[i]
        start = [fb.density(g, i, state) for state in initial]
        electric = [sum(e[d] ** 2 / 2 for d in bd) for e, z in final]
        magnetic = [9 * a * z[i] ** 2 for e, z in final]
        mixed = [-z[i] * sum(e[d] for d in bd) for e, z in final]
        energy = [fb.density(g, i, state) for state in final]
        assert all(
            x + y + z == w
            for x, y, z, w in zip(electric, magnetic, mixed, energy, strict=True)
        )
        balances[i] = [v - u for u, v in zip(start, energy, strict=True)]
        if not any(start + energy):
            continue
        slope = packed(81, map(run.slope, (electric, magnetic, mixed, energy)))
        deltas[i] = slope[-1]
        faces[names[i]] = [
            a,
            packed(3, [3 * a * z[i] for e, z in final]),
            *(packed(648, row) for row in (start, electric, magnetic, mixed, energy)),
            slope,
        ]
    edges = {}
    for d in sorted({min(d, d[::-1]) for i in source for d in g.boundary[i]}):
        i, j = g.index[d], g.index[d[::-1]]
        before = [e[d] for e, z in initial]
        after = [e[d] for e, z in final]
        if not any(before + after):
            continue
        flow = [fb.outward(d, i, j, u, v) for u, v in zip(initial, final, strict=True)]
        for k, x in enumerate(flow):
            balances[i][k] += x
            balances[j][k] -= x
        edges[dart(d)] = [
            names[i],
            names[j],
            packed(18, before),
            packed(18, after),
            packed(648, flow),
            packed(81, [run.slope(flow)])[0],
        ]
    assert not any(any(values) for values in balances)
    assert all(sum(row[6][k] for row in faces.values()) == 16 * 648 for k in range(4))
    receiver = g.index[q[::-1]]
    ring = {receiver} | {g.index[d[::-1]] for d in g.boundary[receiver]}
    energy = [sum(fb.density(g, i, z) for i in ring) for z in final]
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "words": run.WORDS,
        "owner_prefix": BASE,
        "face_columns": [
            "weight",
            "3b1",
            "648U0",
            "648electric",
            "648magnetic",
            "648mixed",
            "648U1",
            "81slopes_electric_magnetic_mixed_U1",
        ],
        "edge_columns": [
            "forward_face",
            "reverse_face",
            "18E0",
            "18E1",
            "648outward",
            "81slope_outward",
        ],
        "Q_ring_times_162": packed(162, energy),
        "Q_ring_balanced": packed(81, [run.slope(energy)])[0],
        "Q_ring_reweighted": packed(81, [(energy[1] + energy[2]) / 2 - energy[3]])[0],
        "faces": faces,
        "edges": edges,
        "positive": sum(max(0, w) for w in deltas),
        "negative": sum(min(0, w) for w in deltas),
        "radial": {k: profile(g, deltas, g.index[d]) for k, d in centres.items()},
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
