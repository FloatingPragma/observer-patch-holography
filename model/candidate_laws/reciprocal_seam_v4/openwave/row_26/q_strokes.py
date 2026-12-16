"""Contact and pulse cost contrasts for the two existing field shears."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path

from . import q_load, q_shape

q = q_shape.q
OUT = Path(__file__).with_suffix(".json")
HALF = F(1, 2)


def energies(g, initial, part=HALF):
    """Endpoint energy, two nonnegative generators and the next endpoint."""
    if not 0 < part < 1:
        raise ValueError("Both intervals must have positive duration")
    e, _z = initial
    assert all(d in g.index for d, v in e.items() if v)
    electric = q_shape.inner(e, e)
    before = sum(q.fb.density(g, i, initial) for i in range(len(g.area)))
    final = q.fb.step(g, initial)
    y = final[1]
    magnetic = sum(9 * a * b * b for a, b in zip(g.area, y, strict=True))
    assert all(d in g.index for d, v in final[0].items() if v)
    after = sum(q.fb.density(g, i, final) for i in range(len(g.area)))
    assert before == after
    return [x / 108 for x in (before, electric / part, magnetic / (1 - part), after)]


def budget(vals):
    jump = [b - a for a, b in pairwise(vals)]
    assert sum(jump) == 0
    return {"costs": vals, "switches": jump}


def contrast(g, e, a, b, part=HALF):
    phases = q_load.qa.PHASE
    rows = []
    for i, j in product((-1, 1), repeat=2):
        trial = q_load.kick(g, e.copy(), [(a, i * phases), (b, j * phases)])
        rows.append([i * j * x / 4 for x in energies(g, trial, part)])
    return budget(list(map(sum, zip(*rows, strict=True))))


def electric(g, e, d, extra, part=HALF):
    rows = []
    for i, j in product((0, 1), repeat=2):
        probe = defaultdict(F, q_shape.linear((1, e), (j, extra)))
        q.fb.add(probe, d, 4 * i)
        costs = energies(g, (probe, [F()] * len(g.area)), part)
        rows.append([(-1) ** (i + j) * x / 2 for x in costs])
    return budget(list(map(sum, zip(*rows, strict=True))))


def report():
    p, h, s, ids = q.apparatus()
    g = p.chart
    ab, cd = s.edges[1:]
    records = {}
    for name, i in zip(q.NAMES, ids, strict=True):
        e = q.sharp(h, s, i, False)
        records[name] = {
            "baseline": budget(energies(g, (e.copy(), [F()] * len(g.area)))),
            "same": contrast(g, e, ab, ab),
            "shared": contrast(g, e, ab, cd),
            "remote": contrast(g, e, ab, q.CLOCK),
        }
    _, settings = q_shape.design(g, q_shape.observed(g, h, s, ids))
    e = q.sharp(h, s, ids[0], False)
    turns = {k: q_shape.turns(g, settings[k]) for k in ("gain", "shape")}
    turns["joint"] = q_shape.linear(
        (F(19, 3), turns["gain"]), (F(1, 3), turns["shape"])
    )
    drives = {k: electric(g, e, ab, w) for k, w in turns.items()}
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "AB": list(ab),
        "electric_fraction": HALF,
        "pulses": records,
        "AD": drives,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
