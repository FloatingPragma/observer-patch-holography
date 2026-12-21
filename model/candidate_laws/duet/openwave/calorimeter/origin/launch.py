"""Read an identical stopped trace at 7, then ask the sign to move again."""

from hashlib import sha256
from itertools import pairwise, product
import gzip
import json
import numpy as np

from .audit import ADJ, EDGES, HERE, LEFT, P, RIGHT, law, save, unstable

SEED = 202612220037
GRAPH = law.graph()
FILE = HERE / "records.json.gz"


def one(a, b, route, cut=()):
    loads = np.ones(20, dtype=int)
    extra = ((LEFT, a), (RIGHT, b))
    if route == 11:
        assert a == b
        extra = (((9, 19), 1), ((15, 6), 1), ((10, 11), a), ((14, 13), a))
    if cut:
        assert route == 11
        extra = tuple((edge, a) for edge in cut)
    for (u, v), s in (*extra, ((0, 2), 1)):
        loads[u] += s
        loads[v] -= s
    loads[8] += 1
    sim = law.ExponentialRepair(loads, *GRAPH)
    sim.reserve2[:] = 6
    sim.reserve2[[2, 1, 3, 4, 7]] = 7
    sim.reserve2[8] = 9
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    assert sim.energy2 == 134 + 4 * len(extra)
    sim.check()
    rng = np.random.default_rng(SEED)
    records = []
    versions = [0] * 20
    ticks = [0] * 20
    banks = [set() for _ in range(20)]

    def finish(stage, op, expected):
        homes = sim.actors(op)
        while True:
            rec, replies = sim.compare(op, rng)
            answers = []
            for i, h in enumerate(homes):
                assert replies[i]["home"] == h
                versions[h] += 1
                ticks[h] += int(replies[i]["answer"] == "ready")
                banks[h].add(len(records))
                answers.append(replies[i]["answer"])
            records.append(
                dict(
                    stage=stage,
                    homes=homes,
                    versions=[versions[h] for h in homes],
                    ticks=[ticks[h] for h in homes],
                    answers=answers + [r["answer"] for r in replies[len(homes) :]],
                    **rec,
                )
            )
            if rec["outcome"] == "waiting":
                continue
            assert rec["outcome"] in expected
            return rec["outcome"]

    def link(stage, u, v, answer, kind="load", sign=1):
        edge = EDGES.index(tuple(sorted((u, v))))
        setting = int((u > v) == (sign == 1))
        return finish(stage, law.Opportunity(kind, edge, setting), (answer,))

    def face(stage, i, payee, expected):
        return finish(
            stage, law.Opportunity("face", i, sim.face_homes[i].index(payee)), expected
        )

    for (u, v), _ in extra:
        link("extra", u, v, "strict")
    link("writer", 2, 1, "odd", sign=-1)
    link("writer", 1, 0, "strict", sign=-1)
    face("writer", 0, 0, ("stable",))
    assert not unstable(sim.electric)

    def survey(tag):
        if route == 11:
            for j in range(12):
                face(tag, j, sim.face_homes[j][0], ("stable",))

    survey("before")
    for u, v in pairwise(P):
        link("carry", u, v, "odd")
    assert unstable(sim.electric) == (0, 10)
    assert sim.reserve2[7] == 6
    face("release", 0, 4, ("released",))
    assert not unstable(sim.electric)
    face("release", 10, 4, ("stable",))
    link("release", 7, 17, "insufficient_reserve")
    # Additional comparisons contain no information about the hidden signs.
    face("test", 7, 3, ("stable",))
    face("test", 11, 4, ("stable",))
    survey("after")
    for _ in range(2):
        link("fund", 4, 7, "transferred", "reserve")
    supply = {6: [0, 6, 16], 11: [0, 6, 16], 12: [0, 4, 7, 17]}[route]
    for u, v in pairwise(supply):
        link("fund", u, v, "transferred", "reserve")
    access = {6: [7, 16, 6], 11: [7, 16, 11], 12: [7, 17, 12]}[route]
    for u, v in pairwise(access):
        link("approach", u, v, "odd")
    target = {6: 15, 11: 10, 12: 13}[route]
    assert sim.reserve2[route] == 6 and sim.reserve2[target] == 7
    answer = "odd" if (a < 0 if route == 6 else b > 0) else "insufficient_reserve"
    link("read", route, target, answer)
    while True:
        paid = False
        for j in range(12):
            paid |= (
                face("complete", j, sim.face_homes[j][0], ("released", "stable"))
                == "released"
            )
        if not paid:
            break
    bound = int(law.sphere._flood(ADJ)["latest_seal_version"])
    assert int(law.sphere._consent(sim.load, np.array(ADJ).T, bound)) == 2
    for _ in range(bound):
        banks = [t.union(*(banks[j] for j in ADJ[h])) for h, t in enumerate(banks)]
    assert all(len(t) == len(records) for t in banks)
    sim.check()
    return records


def observer(rows, h):
    records = sorted(
        (r for r in reversed(rows) if h in r["homes"]),
        key=lambda r: r["versions"][r["homes"].index(h)],
    )
    total = 0
    for i, r in enumerate(records):
        k = r["homes"].index(h)
        total += int(r["answers"][k] == "ready")
        assert r["ticks"][k] == total and r["versions"][k] == i + 1
    return records


def score(rows, h):
    tape = observer(rows, h)
    (end,) = [r for r in tape if r["stage"] == "read" and r["outcome"] != "waiting"]
    (fresh,) = [r for r in tape if r["stage"] == "approach" and r["outcome"] == "odd"]
    k = end["homes"].index(h)

    def ordered(snapshot, field):
        return end[snapshot][field][:: 1 - 2 * k]

    assert ordered("before", "reserve2") == [6, 7]
    assert ordered("after", "reserve2") == (
        [8, 7] if end["outcome"] == "odd" else [6, 7]
    )
    return dict(
        moved=ordered("after", "load") == [1, 2],
        ready_ticks=end["ticks"][k] - fresh["ticks"][fresh["homes"].index(h)],
        prices=ordered("after", "reserve2"),
    )


def collect(raw):
    traces = {}
    results = {}
    for k, rows in json.loads(raw).items():
        a, b, h = map(int, k.split(","))
        for j in range(20):
            tape = observer(rows, j)
            if j in (4, 7):
                visible = [
                    r
                    for r in tape
                    if r["stage"] in ("writer", "carry", "release", "test")
                ]
                assert traces.setdefault(j, visible) == visible
        results[k] = score(rows, h)
        assert results[k]["moved"] == (a < 0 if h == 6 else b > 0)
    return dict(
        seed=SEED,
        sha256=sha256(raw).hexdigest(),
        matched_questions={k: len(t) for k, t in traces.items()},
        results=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    books = {
        f"{a},{b},{r}": one(a, b, r) for a, b, r in product((-1, 1), (-1, 1), (6, 12))
    }
    raw = json.dumps(
        books, separators=(",", ":"), default=lambda val: val.item()
    ).encode()
    if FILE.exists():
        assert gzip.decompress(FILE.read_bytes()) == raw
    else:
        FILE.write_bytes(gzip.compress(raw, mtime=0))
    data = collect(raw)
    save(HERE / "launch.json", data)
    print(data)
