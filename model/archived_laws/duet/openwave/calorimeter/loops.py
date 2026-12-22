"""Three closed trips for a quadratic calibration. No displaced-source bills enter."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop
from model.candidate_laws.duet.quantum.instrument import event

from .release import setup

RECEIPT = Path(__file__).with_suffix(".json")
ROUTES = (
    (0, 1, 2, 3, 4, 0),
    (0, 1, 5, 19, 9, 2, 3, 4, 0),
    (0, 1, 5, 19, 9, 2, 3, 4, 7, 16, 6, 0),
)


def totals(f, A):
    g = A @ f
    return [int(f @ f), int(f @ g), int(g @ g)]


def solve(rows):
    a = [[F(x) for x in row] for row in rows]
    for i in range(3):
        pivot = next(k for k in range(i, 3) if a[k][i])
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(3):
            if i != j:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i], strict=True)]
    return [row[-1] for row in a]


def survey(adj):
    edges = set()

    def walk(i):
        for j in adj[i]:
            key = tuple(sorted((i, j)))
            if key in edges:
                continue
            edges.add(key)
            yield i, j
            yield from walk(j)
            yield j, i

    return list(walk(0))


def reference(i, path):
    graph, adj, C, _ = setup()
    loads = np.ones(20, int)
    loads[0] = 2
    sim = law.ExponentialRepair(loads, *graph)
    rng = np.random.default_rng([202612220027, 4, i])
    log = []
    ticks = Counter()

    def ask(op):
        masks = []
        homes = sim.actors(op)
        while True:
            rec, ans = sim.compare(op, rng)
            bits = [int(a["answer"] == "ready") for a in ans[:2]]
            masks.append(bits[0] + 2 * bits[1])
            ticks.update({int(k): n for k, n in zip(homes, bits, strict=True)})
            if rec["outcome"] != "waiting":
                break
        log.append(
            [
                int(op.index),
                int(op.choice),
                bytes(masks).hex(),
                [int(a["answer"]) for a in ans[2:]],
            ]
        )
        return rec

    debit = 0
    for x, y in pairwise(path):
        r = ask(loop.move(sim, x, y, 1))
        assert r["outcome"] == "odd"
        assert r["before"]["load"] != r["after"]["load"]
        debit += sum(r["before"]["reserve2"]) - sum(r["after"]["reserve2"])
    assert np.array_equal(sim.load, loads) and debit % 2 == 0
    # The reserve survey starts where the traveller returned. Each
    # directed payment is reversed after visiting its descendant edges.
    before = sim.reserve2.copy()
    observed = {}
    for x, y in survey(adj):
        r = ask(event(sim, sorted((x, y)), int(x > y), "reserve"))
        assert r["outcome"] == "transferred"
        reading = int(r["before"]["electric"][0])
        assert observed.setdefault(int(r["index"]), reading) == reading
    assert np.array_equal(before, sim.reserve2) and len(observed) == 30
    f = C.T @ np.array([observed[k] for k in range(30)])
    A = 5 * np.eye(12, dtype=int) - C.T @ C
    return dict(
        path=list(path),
        debit=debit // 2,
        features=totals(f, A),
        face=f.tolist(),
        ticks=[ticks[k] for k in range(20)],
        approvals=log,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    runs = [reference(i, path) for i, path in enumerate(ROUTES)]
    weights = solve([r["features"] + [r["debit"]] for r in runs])
    hundred_twenty = [int(v * 120) for v in weights]
    assert weights == [F(k, 120) for k in (25, 6, 1)]
    return dict(runs=runs, numerator=hundred_twenty, denominator=120)


def verify():
    data = collect()
    assert data == json.loads(RECEIPT.read_text())
    return data


if __name__ == "__main__":
    data = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=1) + "\n")
    assert data == json.loads(RECEIPT.read_text())
    print([r["features"] + [r["debit"]] for r in data["runs"]])
