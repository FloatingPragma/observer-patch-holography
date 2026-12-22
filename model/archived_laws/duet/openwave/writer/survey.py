"""Read a whole signed work profile on each routed and cancelled preparation."""

from collections import deque
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from itertools import combinations, pairwise
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from . import paths, packing
from .. import holder_rate
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.quantum.instrument import event


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "packed.json.gz"
RECEIPT = HERE / "survey.json"
SEED = 202612212346


def openings():
    # Reconstruct the pulse by matching successive local receipt and departure ticks.
    data = gzip.decompress(holder_rate.ARCHIVE.read_bytes())
    assert (
        sha256(data).hexdigest()
        == json.loads(holder_rate.RECEIPT.read_text())["archive"]
    )
    selected = []
    for u, trial in zip(holder_rate.STARTS, json.loads(data), strict=True):
        moves = []
        for _, _, k, homes, _, t, _, _, outcome in reversed(trial):
            if outcome == "transferred":
                moves.append((homes[k], t[k], homes[1 - k], t[1 - k]))
        reached = {u}
        path = [u]
        last = 0
        while moves:
            step = min((m for m in moves if m[0] == path[-1]), key=lambda x: x[1])
            moves.remove(step)
            _, depart, v, arrive = step
            assert depart > last
            last = arrive
            if v in path:
                path = path[: path.index(v) + 1]
            else:
                path.append(v)
            if v not in reached:
                selected.append(("pulse", tuple(path)))
                reached.add(v)
    longest = next(
        p for v in range(1, 20) for p, n in paths.routes(0, v) if len(p) == 20
    )
    return selected + [("long", longest), ("blank", longest)]


def parking(path):
    adj = paths.graph()
    seats = [(x, None) for x in range(20) if x not in path]
    seats.extend(
        (b, a) for i, a in enumerate(path[:-2]) for b in path[i + 2 : -1] if b in adj[a]
    )
    for (x, a), (y, b) in combinations(seats, 2):
        if y not in adj[x] and x != y and (a is None or a != b) and x != b and y != a:
            return (x, a), (y, b)
    raise AssertionError("No parking sites")


@cache
def route(a, b, avoid=None):
    todo = deque([(a,)])
    seen = {a, avoid}
    while todo:
        p = todo.popleft()
        if p[-1] == b:
            assert len(p) <= 6
            return p
        for v in paths.graph()[p[-1]]:
            if v not in seen:
                todo.append(p + (v,))
                seen.add(v)
    raise AssertionError("No connecting route")


@cache
def tour(x, y):
    # Span the sphere except y, with a shortest path tree from x.
    tree = [route(x, v, y)[-2:] for v in range(20) if v not in (x, y)]
    extra = [
        e for e in paths.edges() if y not in e and e not in tree and e[::-1] not in tree
    ]
    ops = []

    def visit(a):
        for b, c in tree:
            if a == b:
                ops.append((b, c, True))
                visit(c)
                ops.append((c, b, False))
        for b, c in extra:
            if b == a:
                ops.extend([(b, c, True), (c, b, False)])

    visit(x)
    for c in paths.graph()[y]:
        assert c != x
        ops.extend([(y, c, True), (c, y, False)])
    assert len(ops) == 60 and sorted(
        tuple(sorted((i, j))) for i, j, test in ops if test
    ) == list(paths.edges())
    return ops


def generate_one(graph, label, path, sign, seed, bound):
    rng = np.random.default_rng(seed)
    park = parking(path)
    (x, _), (y, _) = park
    u, v = path[0], path[-1]
    load = np.ones(20, int)
    load[x] += sign
    load[y] -= sign
    if label != "blank":
        load[u] += 1
        load[v] -= 1
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    records = []
    ticks = [0] * 20
    versions = [0] * 20
    bank = [set() for _ in range(20)]
    adj = paths.graph()

    def finish(op, stage):
        homes = list(sim.actors(op))
        while True:
            rec, replies = sim.compare(op, rng)
            for i, r in zip(homes, replies[: len(homes)], strict=True):
                assert r["home"] == i and r["kind"] == "readiness"
                bank[i].add(len(records))
                versions[i] += 1
                ticks[i] += int(r["answer"] == "ready")
            delta = sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"])
            records.append(
                [
                    stage,
                    op.kind,
                    op.index,
                    op.choice,
                    homes,
                    [versions[i] for i in homes],
                    [ticks[i] for i in homes],
                    [r["answer"] for r in replies],
                    rec["outcome"],
                    delta,
                ]
            )
            if rec["outcome"] != "waiting":
                return rec["outcome"]

    def hop(a, b, t, stage, cancel=False):
        assert sim.load[a] == 1 + t and sim.load[b] == 1 - int(cancel) * t
        assert finish(move(sim, a, b, t), stage) == ("strict" if cancel else "odd")

    def signal(a, b):
        for i, j in pairwise(route(a, b)):
            op = event(sim, sorted((i, j)), int(i > j), "reserve")
            assert finish(op, "ack") == "transferred"

    if label != "blank":
        for i, j in pairwise(path):
            hop(i, j, 1, "writer", j == v)
            for (h, s), t in zip(park, (sign, -sign)):
                if s == i:
                    hop(h, s, t, "park")
        end = v
        for (h, s), t in zip(park, (sign, -sign)):
            if s is not None:
                signal(end, s)
                hop(s, h, t, "unpark")
                end = h
        signal(end, x)
    original = sim.electric.copy()
    initial = sim.reserve2.copy()
    for k, (a, b, test) in enumerate(tour(x, y)):
        if k == 54:
            assert np.array_equal(original, sim.electric)
            assert np.array_equal(initial, sim.reserve2)
            signal(x, y)
            initial = sim.reserve2.copy()
        hop(a, b, sign if k < 54 else -sign, "probe" if test else "undo")
    assert np.array_equal(original, sim.electric)
    assert np.array_equal(initial, sim.reserve2)
    signal(y, x)
    for i, j in pairwise(route(x, y)):
        hop(i, j, sign, "close", j == y)
    while True:
        changed = False
        for k in range(12):
            result = finish(law.Opportunity("face", k, 0), "settle")
            assert result in ("stable", "released")
            changed |= result == "released"
        if not changed:
            break
    assert np.all(sim.load == 1)
    assert np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    for _ in range(bound):
        bank = [s.union(*(bank[j] for j in adj[i])) for i, s in enumerate(bank)]
    assert all(len(s) == len(records) for s in bank)
    return records


def one_trial(settings):
    label, path, sign, seed = settings
    bound = int(law.sphere._flood(paths.graph())["latest_seal_version"])
    rows = generate_one(law.graph(), label, path, sign, seed, bound)
    return json.dumps(rows, default=lambda x: x.item(), separators=(",", ":")).encode()


def generate():
    settings = [
        (label, path, sign, [SEED, k, int(sign < 0)])
        for k, (label, path) in enumerate(openings())
        for sign in (1, -1)
    ]
    with ProcessPoolExecutor(max_workers=2) as pool:
        return b"[" + b",".join(pool.map(one_trial, settings)) + b"]"


if __name__ == "__main__":
    assert __debug__
    if "--generate" in sys.argv:
        new = generate()
        assert packing.expand(gzip.decompress(ARCHIVE.read_bytes())) == new
        print(len(new))
