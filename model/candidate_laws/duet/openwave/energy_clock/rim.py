"""Separating regions on which every crossing question has equal signed readings."""

from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch
from model.candidate_laws.duet.receipts import same
from . import prepare

OUT = Path(__file__).with_suffix(".json")


def addresses():
    for k, n, choices in (("load", 30, 2), ("reserve", 30, 2), ("face", 12, 5)):
        for i, b in product(range(n), range(choices)):
            yield law.Opportunity(k, i, b)


def support(sim, edge):
    k = sim.mesh.pair.tolist().index(list(edge))
    faces = np.flatnonzero(sim.cycles[k]).tolist()
    assert len(faces) == 2
    return sorted(set.union(*(set(sim.face_homes[f]) for f in faces)))


def crossing(homes, S):
    return bool(S.intersection(homes) and set(homes) - S)


def local(sim, op, mask):
    homes = sim.actors(op)
    bits = tuple((mask >> k) & 1 for k in range(len(homes)))
    rec, read = sim.compare(op, Branch(bits))
    assert len(read) == len(homes)
    return rec, [r["answer"] for r in read]


def cuts(x, y):
    inner = set(support(x, prepare.A))
    outer = set(support(x, prepare.B))
    assert len(inner) == len(outer) == 8 and not inner & outer
    free = set(range(20)) - inner - outer
    cuts = []
    for n in range(len(free) + 1):
        for t in combinations(sorted(free), n):
            S = inner | set(t)
            boundary = [op for op in addresses() if crossing(x.actors(op), S)]
            faces = sorted({op.index for op in boundary if op.kind == "face"})
            edges = sorted({op.index for op in boundary if op.kind == "load"})
            for op in boundary:
                assert x.snapshot(op) == y.snapshot(op)
            cuts.append(
                dict(region=sorted(S), faces=faces, edges=edges, settings=len(boundary))
            )
    assert len(cuts) == 16
    return cuts


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    entries = {}
    for j in "AB":
        x = prepare.prepare("A", j)
        y = prepare.prepare("B", j)
        regions = cuts(x, y)
        visible = []
        total = 0
        # One native sequence, including both settings, all payees and
        # every wait mask. Both clocks have the same count at each step.
        for op in addresses():
            homes = x.actors(op)
            seen = any(crossing(homes, set(row["region"])) for row in regions)
            if x.snapshot(op) != y.snapshot(op):
                assert not seen
                visible.append([op.kind, op.index, op.choice])
            for mask in range(2 ** len(homes)):
                a = local(x, op, mask)
                b = local(y, op, mask)
                if seen:
                    assert a == b
                    total += 1
                assert a[1] == b[1]
                assert np.array_equal(x.reserve2, y.reserve2)
        assert len(visible) == 2 * 4 + 4 * 5
        entries[j] = dict(different_settings=visible, matched_crossing_questions=total)
    assert entries["A"] == entries["B"]
    return dict(arms=entries, regions=regions)


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data["arms"]["A"], data["regions"][0], data["regions"][-1])
