"""Replay clock reports on complete levels 0 to 5 and the bounded Level 202 patch."""

from collections import deque
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement, VERSION
from opening import prepare


def paths(a, d):
    distance, routes = {0: 0}, {0: [(0,)]}
    queue = deque([0])
    while queue:
        u = queue.popleft()
        if distance[u] >= d:
            continue
        for v in map(int, a.near[u]):
            if v == a.sink:
                continue
            if v not in distance:
                distance[v] = distance[u] + 1
                routes[v] = []
                queue.append(v)
            if distance[v] == distance[u] + 1:
                routes[v].extend(p + (v,) for p in routes[u])
    eligible = [u for u in routes if u > 1 and distance[u] == d]
    b = min(eligible, key=lambda u: (-len(routes[u]), u))
    return b, routes[b]


def settle(a, measured):
    replays = []
    for reverse in (False, True):
        state = Settlement(a).advance(reverse=reverse)
        assert state.settled
        books = {u: state.words(u).tobytes().hex() for u in measured}
        reports = []
        for i, u in enumerate((0, a.bea)):
            marks = state.front[i, :state.credit[u]].tolist()
            journal = state.journal(u)
            assert marks == [
                r["latestForeignCredit"] for r in journal if r["kind"] == "credit"
            ]
            reports.append(marks)
        replays.append((state.fingerprint(), books, reports))
    assert replays[0] == replays[1]
    return replays[0]


def adjacent(level):
    a = prepare(level)
    pair = 0, a.bea
    digest, books, reports = settle(a, pair)
    return [level, 1477, 4, 1, False], digest, [
        (a.address(u), books[u], m) for u, m in zip(pair, reports, strict=True)
    ]


def separated(level, d, stock, seed=1477, reverse_priority=False):
    a = prepare(level, stock=stock, seed=seed, reverse_priority=reverse_priority)
    b, routes = paths(a, d)
    assert b % 2 == 1 and len(routes) >= 2
    # Change only the second registration on the ordinary opening.
    a = replace(a, bea=b)
    measured = sorted({u for p in routes for u in p})
    incoming = {u: list(map(int, a.priority[u])) for u in measured}
    links = {u: list(map(int, a.near[u])) for u in measured}
    side = []
    for u, pos in ((0, 1), (b, -2)):
        others = set(incoming[u]) - {-1} - {p[pos] for p in routes}
        side.append(min(others))
    digest, books, marks = settle(a, measured)
    return dict(
        level=level, d=d, stock=stock, seed=seed, reverse_priority=reverse_priority,
        B=b, addresses={u: a.address(u) for u in measured}, routes=routes,
        side=side, incoming=incoming, links=links, fp=digest, books=books, marks=marks,
    )


def replay(name, rows):
    data = json.dumps(list(rows), separators=(",", ":")).encode()
    file = HERE / (name + ".json.gz")
    if not file.exists():
        with file.open("xb") as target:
            target.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print(name, sha256(data).hexdigest())


def audit_visits():
    """Check a consequence for the service rule after reading the two books."""
    sys.path.insert(0, str(HERE))
    import read

    for key, digest, pair in read.records("plain"):
        x, y = (read.ticks(book, m) for _, book, m in pair)
        left, right = read.compare(x, y)
        starts = list(read.doubles(right, left)), list(read.doubles(left, right))
        bank = Settlement(prepare(key[0]))
        readers = (0, bank.a.bea)
        arrivals = ([], [])
        step = 0
        while not bank.settled:
            lane = 1 - step % 2
            u = readers[lane]
            before = int(bank.credit[u])
            bank.advance(limit=1)
            if bank.credit[u] > before:
                arrivals[lane].append(step)
            step += 1
        assert bank.fingerprint() == digest
        for u, times, ticks, marks in zip(readers, arrivals, (x, y), starts, strict=True):
            assert len(times) == len(ticks)
            skipped = [(times[v+1] - times[v])//2 - 1 for v in marks]
            if skipped:
                assert min(skipped) >= 2
                print("Empty intakes", key[0], u, len(skipped), min(skipped), max(skipped))


if __name__ == "__main__":
    if not __debug__ or VERSION != "level_indexed_repair/0.1":
        raise SystemExit("Use Level-Indexed Repair 0.1 with assertions enabled")
    replay("plain", map(adjacent, range(6)))
    panel = product((2, 3, 4, 5, 202), (3, 5), (4, 3))
    replay("separated", (separated(*key) for key in panel))
    audit_visits()
