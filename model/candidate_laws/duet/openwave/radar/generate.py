"""Project the complete lottery to unique-spare returns and replay native questions."""

from functools import cache
from hashlib import sha256

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch

STARTS = (0, 13, 5, 19)
SEED = 202612220420
RUNS = 128
BLOCK = 65536
P = float(np.exp((law.GAMMA - 3) / 16))
Q = float(P * np.exp(-1 / 32))


def opening(home):
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2.fill(6)
    sim.reserve2[home] += 1
    sim.hands[:] = np.eye(5)[3]
    sim.energy2 = sim.total()
    sim.check()
    return sim


@cache
def table():
    sim = opening(0)
    entries = []
    for kind, p in zip(("load", "face", "reserve"), law.OFFER_WEIGHTS, strict=True):
        n = len(sim.face_homes) if kind == "face" else len(sim.mesh.pair)
        for idx in range(n):
            count = 5 if kind == "face" else 2
            for bit in range(count):
                weight = 1200 * p / (n * count)
                assert weight == round(weight)
                entries.extend([law.Opportunity(kind, idx, bit)] * int(weight))
    assert len(entries) == 1200
    slots = np.full((1200, 5), 20, dtype=np.int8)
    for i, op in enumerate(entries):
        group = sim.actors(op)
        slots[i, : len(group)] = group
    kinds = np.array([op.kind for op in entries])
    side = np.array([op.choice for op in entries])
    mask = kinds != "reserve"
    assert np.all(np.bincount(slots[mask].ravel())[:20] == 153)
    return entries, slots, kinds, side


def project(home, seed):
    """Every question and every participating home. Only reserve payments change rates."""
    rng = np.random.default_rng(seed)
    _, actors, kinds, side = table()
    current = home
    paid, ids, randoms = [], [], []
    complete = 0
    while complete < RUNS:
        draw = rng.integers(1200, size=BLOCK)
        u = rng.random((BLOCK, 5))
        idx = np.flatnonzero(kinds[draw] == "reserve")
        slots = draw[idx]
        sender = side[slots]
        # Conditional on the holder being asked to send. Other offers never move it.
        possible = (u[idx, sender] < Q) & (u[idx, 1 - sender] < P)
        for k in idx[possible]:
            a = draw[k]
            if current == actors[a, side[a]]:
                current = int(actors[a, 1 - side[a]])
                paid.append((len(ids) * BLOCK + int(k), current))
                complete += current == home
                if complete == RUNS:
                    break
        ids.append(draw)
        randoms.append(u)
    moves, destinations = np.asarray(paid).T
    size = moves[-1] + 1
    draw = np.concatenate(ids)[:size]
    u = np.concatenate(randoms)[:size]
    holder = np.repeat(np.r_[home, destinations[:-1]], np.diff(np.r_[-1, moves]))
    group = actors[draw]
    ready = u < np.where(group == holder[:, None], Q, P)
    return draw, holder, ready, moves, destinations


def counters(draw, holder, ready, moves, destinations, home):
    """One row per local service interval. No ordering between disjoint encounters."""
    _, actors, kinds, _ = table()
    group = actors[draw]
    load = kinds[draw] == "load"
    face = kinds[draw] == "face"
    belongs = group == holder[:, None]
    emitter = group == home
    a, b = emitter.any(axis=1), belongs.any(axis=1)
    ra = (emitter & ready).any(axis=1)
    rb = (belongs & ready).any(axis=1)

    def count(mask):
        c = np.cumsum(mask, dtype=np.int64)[moves]
        return np.diff(np.r_[0, c])

    # Departure to arrival. The origin totals need no intermediate boundary.
    # Shared events are named by the relay lists, including both ready bits.
    sender = np.stack([count(a & x) for x in (load, face, (load | face) & ra)], axis=1)
    relay = np.stack(
        [
            count(b & x)
            for x in (
                load,
                face,
                (load | face) & rb,
                a & load,
                a & face,
                a & (load | face) & ra,
                a & (load | face) & rb,
            )
        ],
        axis=1,
    )
    first = 0
    records = []
    for i in np.flatnonzero(destinations == home):
        assert first < i
        # Before the first departure the spare is at home and the clock is off.
        rows = slice(first + 1, i + 1)
        path = destinations[first:i].tolist()
        records.append([path, sender[rows].sum(axis=0).tolist(), relay[rows].tolist()])
        first = i + 1
    assert first == len(moves)
    return records


def replay(home, draw, holder, ready, moves, destinations):
    """First complete circuit. Recompute the matched counts from separate local tapes."""
    ops, _, _, _ = table()
    last = int(moves[np.flatnonzero(destinations == home)[0]])
    sim = opening(home)
    tape = [[] for _ in range(20)]
    digest = sha256()
    for i in range(last + 1):
        op = ops[draw[i]]
        group = sim.actors(op)
        assert sim.reserve2[holder[i]] == 7
        key = [int(not r) for r in ready[i, : len(group)]]
        bill, answers = sim.compare(op, Branch(key))
        paid = bill["outcome"] == "transferred"
        tag = (op.kind, group, tuple(len(tape[j]) for j in group))
        digest.update(bytes([int(draw[i]) // 256, int(draw[i]) % 256, *key]))
        for j, ans, k in zip(group, answers, key, strict=True):
            assert ans["home"] == j and ans["answer"] == ("wait" if k else "ready")
            assert abs(ans["probabilities"][0] - (Q if j == holder[i] else P)) < 1e-12
            tape[j].append((tag, paid, 1 - k, op.choice))
    sim.check()
    sim.budget_check()
    assert np.all(sim.load == 1) and np.all(sim.electric == 0)
    assert sim.reserve2[home] == 7
    targets = {}
    for j, rows in enumerate(tape):
        for n, (tag, paid, _, side) in enumerate(rows):
            if paid and tag[1][side] == j:
                targets[j, n] = (tag[1][1 - side], tag[2][1 - side])

    def notes(rows):
        return {t: r for t, _, r, _ in rows if t[0] != "reserve"}

    def totals(d):
        return [sum(t[0] == kind for t in d) for kind in ("load", "face")] + [
            sum(d.values())
        ]

    start = min(i for j, i in targets if j == home)
    j, first = targets[home, start]
    path, intervals = [], []
    while j != home:
        path.append(j)
        end = min(i for a, i in targets if a == j and i > first)
        intervals.append(notes(tape[j][first + 1 : end]))
        j, first = targets[j, end]
    origin = notes(tape[home][start + 1 : first])
    rows = []
    for leg in intervals:
        shared = {t: r for t, r in leg.items() if t in origin}
        assert shared.keys() == {t for t in leg if home in t[1]}
        rows.append(
            totals(leg)
            + totals(shared)[:2]
            + [sum(origin[t] for t in shared), sum(shared.values())]
        )
    return [path, totals(origin), rows], dict(
        questions=last + 1, sha256=digest.hexdigest()
    )


def fresh():
    result = []
    for j, home in enumerate(STARTS):
        trial = project(home, SEED + j)
        data = counters(*trial, home)
        first, audit = replay(home, *trial)
        assert len(data) == RUNS and data[0] == first
        result.append(dict(home=home, seed=SEED + j, native=audit, records=data))
    return result
