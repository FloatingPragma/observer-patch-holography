"""What can two observers recover by composing proper turns at every paid port?"""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
sys.path.insert(0, str(HERE.parents[3]))
try:
    ports = run_path(str(HERE.parents[3] / "ports.py"))
finally:
    sys.path.pop(0)
level = run_path(str(HERE / "larger.py"))
GATE = ports["GATEWAYS"]
CAP = reader["capture"]


def compose(g, h):
    return tuple(g[i] for i in h)


def table():
    identity = tuple(range(12))
    turns = []
    for ring in ports["RINGS"]:
        g = list(identity)
        opposite = ports["OPPOSITE"]
        for i, j in zip(ring, ring[1:] + ring[:1], strict=True):
            g[i], g[opposite[i]] = j, opposite[j]
        turns.append(tuple(g))
    rotations = [identity]
    for g in rotations:
        for t in turns:
            h = compose(g, t)
            if h not in rotations:
                rotations.append(h)
    assert len(rotations) == 60
    numbers = {g: j for j, g in enumerate(rotations)}
    times = [[numbers[compose(g, h)] for h in rotations] for g in rotations]
    inverse = [row.index(0) for row in times]
    generators = []
    for i, turn in enumerate(turns):
        powers = [0]
        for _ in range(4):
            powers.append(times[numbers[turn]][powers[-1]])
        assert len(set(powers)) == 5 and times[numbers[turn]][powers[-1]] == 0
        stabilizer = [numbers[h] for h in rotations if h[i] == i]
        assert set(powers) == {j for j in range(60)
                               if all(times[j][s] == times[s][j] for s in stabilizer)}
        for g in rotations:
            assert compose(g, turn) == compose(turns[g[i]], g)
        generators.append(powers)
    return times, inverse, generators


MUL, INV, POW = table()


def local(a, u, packet):
    neighbours = list(a.near[u])
    lookup = [*GATE]
    for peer in a.priority[u]:
        lookup.append(None if peer < 0 else 12 + GATE[neighbours.index(peer)])
    return tuple(lookup[x & 7] for x in bytes.fromhex(packet))


def menus(raw, fresh):
    for (trial, _, arms, _), label in zip(json.loads(raw), CAP["TRIALS"], strict=True):
        assert tuple(trial) == label
        l, seed, reverse = label
        a = reader["prepare"](l, seed=seed, reverse_priority=reverse)
        sites = [u for u in range(a.sink) if a.active[u]]
        assert all(len(c) == 4 for _, c, _ in arms.values())
        yield label, a, sites, {w: m+c for w, (m, c, _) in arms.items()}
    sites, warm, arms, digests = json.loads(fresh)
    assert len(warm) == 5 and len(digests) == 6 and list(arms) == list(CAP["WORDS"])
    a = reader["prepare"](2, seed=level["SEED"])
    level["links"](a, sites, warm)
    for rows in arms.values():
        level["links"](a, sites, rows)
    yield (2, level["SEED"], False), a, sites, arms


def multiply(g, h):
    return tuple(MUL[x][y] for x, y in zip(g, h, strict=True))


def inverse(g):
    return tuple(INV[x] for x in g)


def short_relation(controls):
    """Minimum length through three, using all pairwise differences."""
    a, b = ({g for x, g in controls if x == letter} for letter in "AB")
    identity = (0,) * len(next(iter(a)))
    delta = {multiply(g, inverse(h)) for family in (a, b) for g in family for h in family}
    if identity in b:
        return 0
    if b & delta:
        return 1
    # delta is closed under inversion and contains the identity.
    tail = {multiply(g, t) for g in b for t in delta}
    if tail & delta:
        return 2
    if any(multiply(g, t) in delta for g in tail for t in delta):
        return 3
    return None


def classes(controls):
    """Compare the subgroup of differences with all the recorded actions."""
    blank = (0,) * len(controls[0][1])
    group, generators, first = {blank}, [], {}
    for letter, g in controls:
        h = first.setdefault(letter, g)
        delta = multiply(g, inverse(h))
        if delta in group:
            continue
        generators.append(delta)
        queue = list(group)
        for t in queue:
            for d in generators:
                p = multiply(d, t)
                if p not in group:
                    group.add(p)
                    queue.append(p)
        if len(group) == 60**len(blank):
            break
    assert all(g in group for _, g in controls)
    return 60**len(blank) // len(group)


def run(a, sites, words):
    logs = {}
    for word, segments in words.items():
        logs[word] = [(letter, [local(a, u, row[sites.index(u)]) for u in (0, a.bea)])
                      for letter, row in zip(word + CAP["BLOCK"], segments, strict=True)]
    for incoming, outgoing in product(range(5), repeat=2):
        actions = [POW[p][k] for k in (outgoing, incoming) for p in range(12)]
        controls, frames = [], []
        for word, steps in logs.items():
            current = [0, 0]
            checkpoints = []
            for n, (letter, movements) in enumerate(steps, 1):
                command = []
                for i, events in enumerate(movements):
                    g = 0
                    for event in events:
                        g = MUL[actions[event]][g]
                    current[i] = MUL[g][current[i]]
                    command.append(g)
                controls.append((letter, tuple(command)))
                if n in (6, 10):
                    checkpoints.append(tuple(current))
            frames.append(checkpoints)
        results = []
        for focus in ((0,), (1,), (0, 1)):
            def select(frame):
                return tuple(frame[j] for j in focus)
            before, after = [len({select(row[k]) for row in frames}) for k in (0, 1)]
            projected = [(letter, select(g)) for letter, g in controls]
            results.append((before, after, classes(projected), short_relation(projected)))
        yield (incoming, outgoing), results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    raw, fresh = (gzip.decompress(p["ARCHIVE"].read_bytes()) for p in (CAP, level))
    for label, a, sites, words in menus(raw, fresh):
        cases = dict(run(a, sites, words))
        print(label)
        for side in range(3):
            values = [row[side] for row in cases.values()]
            print([Counter(v) for v in zip(*values, strict=True)])
