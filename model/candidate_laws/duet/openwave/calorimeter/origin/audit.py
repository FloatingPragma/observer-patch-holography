"""Identify a single path by two extra approvals. Construct an exact mimic."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law

HERE = Path(__file__).resolve().parent

MESH, DIV, FACE = law.graph()
EDGES = [tuple(x) for x in MESH.pair.tolist()]
ADJ = [
    tuple(np.flatnonzero(row).tolist())
    for row in abs(DIV) @ abs(DIV).T - 3 * np.eye(20, dtype=int)
]
HOMES = [set(sum((list(EDGES[e]) for e in np.flatnonzero(c)), [])) for c in FACE.T]
P = (8, 3, 4, 7)
W = (0, 1, 2)
LEFT = (6, 15)
RIGHT = (13, 12)


def flow(path):
    h = np.zeros(30, dtype=int)
    for a, b in pairwise(path):
        h[EDGES.index(tuple(sorted((a, b))))] += 1 if a > b else -1
    return h


def unstable(h):
    return tuple(np.flatnonzero(abs(h @ FACE) > 2).tolist())


def release(h, i):
    c = FACE[:, i]
    assert abs(h @ c) == 3
    return h - np.sign(h @ c) * c


def singles():
    def paths(path):
        if len(path) > 1:
            yield path
        for j in ADJ[path[-1]]:
            if j not in path and j not in P:
                yield from paths(path + (j,))

    count = Counter()
    both = []
    races = []
    for i in set(range(20)) - set(P):
        for path in paths((i,)):
            count["paths"] += 1
            h = flow(path)
            if unstable(h):
                continue
            count["stable"] += 1
            start = h + flow(P)
            if 0 not in unstable(start):
                continue
            assert any(path[k : k + 3] == W for k in range(len(path) - 2))
            count["face_zero"] += 1
            after = release(start, 0)
            assert 10 not in unstable(after) and after[EDGES.index((7, 17))] == 0
            for f in [7, 11]:
                if f not in unstable(after):
                    count[f"stable_{f}"] += 1
            if set(unstable(after)).isdisjoint({7, 11}):
                both.append(path)
            if (
                unstable(start) == (0, 10)
                and not unstable(after)
                and not unstable(release(start, 10))
            ):
                races.append(path)
    assert both == races == [W]
    assert count["paths"] == 7838 and count["face_zero"] == 36
    examples = {}
    for path in (W, W + (9,), (6,) + W):
        start = flow(P) + flow(path)
        assert not unstable(flow(path))
        after = release(start, 0)
        examples[str(path)] = dict(arrival=unstable(start), after_zero=unstable(after))
    return dict(count=count, both=both, two_face_race=races, examples=examples)


def potentials(x, y):
    # Use a reciprocal unit question x to y. Check all 20 equations.
    L = DIV @ DIV.T
    rhs = [int(i == y) - int(i == x) for i in range(20)]
    rows = [
        [F(t) for t in list(map(int, v[:-1])) + [b]] for v, b in zip(L[:-1], rhs[:-1])
    ]
    for i, row in enumerate(rows):
        p = row[i]
        rows[i] = [x / p for x in row]
        for j, r in enumerate(rows):
            if j != i:
                rows[j] = [a - r[i] * z for a, z in zip(r, rows[i])]
    v = [row[-1] for row in rows] + [F()]
    assert all(3 * v[i] - sum(v[j] for j in ADJ[i]) == rhs[i] for i in range(20))
    return v


def test_more():
    visible = {
        e
        for f in range(12)
        if HOMES[f] & {4, 7}
        for e in np.flatnonzero(FACE[:, f]).tolist()
    }
    assert all(not set(np.flatnonzero(flow(edge))) & visible for edge in (LEFT, RIGHT))
    v = {f"{x}-{y}": potentials(x, y) for x, y in ((7, 17), (7, 16), (8, 18), (8, 7))}

    def effect(h):
        return {
            key: str(sum(int(t) * p for p, t in zip(z, DIV @ h)))
            for key, z in v.items()
        }

    baseline = flow(W)
    single = []
    for i, (u, w) in enumerate(EDGES):
        if i in visible or set((u, w)) & set(P + W):
            continue
        single.append((abs(v["7-17"][u] - v["7-17"][w]), u, w))
    assert max(single)[0] == F(1, 20) < F(effect(baseline)["7-17"])
    cases = {}
    for a, b in product((-1, 1), repeat=2):
        hidden = a * flow(LEFT) + b * flow(RIGHT)
        h = baseline + hidden
        assert not unstable(h)
        stage = h + flow(P)
        assert unstable(stage) == (0, 10)
        values = []
        for current in (stage, release(stage, 0), release(stage, 10)):
            assert current is stage or not unstable(current)
            observed = current - hidden
            assert (current[list(visible)] == observed[list(visible)]).all()
            assert tuple((current @ FACE)[[0, 10]]) == tuple((observed @ FACE)[[0, 10]])
            values.append((current @ FACE).tolist())
        cases[f"{a},{b}"] = dict(effect=effect(h), contrasts=values)
    assert cases["1,1"]["effect"]["7-17"] == "11/60"
    assert cases["-1,-1"]["effect"]["7-17"] == "-1/60"
    return dict(
        visible=[EDGES[e] for e in sorted(visible)],
        baseline=effect(baseline),
        max_single=str(max(single)[0]),
        cases=cases,
    )


def save(path, data):
    body = json.dumps(data, indent=2) + "\n"
    if path.exists():
        assert json.loads(body) == json.loads(path.read_text())
    else:
        path.write_text(body)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    data = dict(single=singles(), more=test_more())
    save(HERE / "audit.json", data)
    print(data["single"])
    print({k: d["effect"] for k, d in data["more"]["cases"].items()})
