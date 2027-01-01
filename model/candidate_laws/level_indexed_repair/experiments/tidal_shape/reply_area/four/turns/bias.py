"""One three-reader dependence, with every two-reader census held fixed."""

from collections import Counter, defaultdict
from gzip import compress, decompress
from itertools import combinations
import json
from math import log
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "read.py"))
CP, E, R = T["CP"], T["E"], T["R"]


def sign(s, w, doors):
    u = 2 - w
    if doors[u][s[u]] == 1 or doors[w][s[w]] == 1:
        return 0
    if s[3] != doors[3].index(4) or doors[1][s[1]] == 4:
        return 0
    selected = (doors[0].index(-1), doors[1].index(4), doors[2].index(4))
    return (-1) ** (
        (s[u] != selected[u]) + (s[w] != selected[w]) + (doors[1][s[1]] != u)
    )


def acquire(row, w, doors, base, mode):
    ids = row["sites"]
    exits = [[(ids + [row["sink"]]).index(v) for v in line] for line in row["doors"]]
    order = [[ids.index(v) for v in line if v in ids] for line in row["inlets"]]
    batch = tuple(i for i in range(3, 7) for v in exits[i] if v == 7)
    assert len(batch) == 5
    logs = [bytearray() for _ in ids]
    h = row["first"].copy()
    schedule = []

    lane = 0

    def pay(grants):
        nonlocal lane
        unspent = Counter(grants)
        hits = 0
        while unspent.total():
            messages = defaultdict(set)
            for i, v in enumerate(ids):
                if v % 2 != lane:
                    continue
                for _ in range(min(3, unspent[i])):
                    j = exits[i][h[i]]
                    logs[i].append(h[i])
                    h[i] = (h[i] + 1) % 3
                    unspent[i] -= 1
                    if j != 7:
                        assert i not in messages[j]
                        messages[j].add(i)
            for j, payers in messages.items():
                for i in sorted(payers, key=order[j].index):
                    unspent[j] += 1
                    logs[j].append(3 + order[j].index(i))
                    hits += i == 2 and j == 3
            lane = 1 - lane
        schedule.append((grants, tuple(map(len, logs))))
        assert hits <= 1
        return hits

    def enter():
        for _ in range(3):
            if pay((2,)):
                return
        raise AssertionError("No entrance from P")

    for _ in range(81):
        enter()

    def read():
        return tuple(next(j for j in reversed(b) if j < 3) for b in logs[3:])

    readings = []
    for state in base:
        assert state == read()
        count = 2 + mode * sign(read(), w, doors)
        for j in range(count):
            assert read() == state
            readings.append(read())
            enter()
            if j < count - 1:
                assert not pay(batch)
    assert read() == base[0] and len(readings) == 110
    return readings, schedule, logs


def score(row, w, doors, readings, schedule, logs, mode):
    turns, credits, _ = T["from_logs"](row, logs, schedule, w, 1, readings)
    # from_logs checks that D's signed surplus picks precisely these repeats.
    advances, repeats = [], []
    for before, after in zip(readings, readings[1:] + readings[:1], strict=True):
        (repeats if before == after else advances).append(before)
    assert len(advances) == len(repeats) == 55
    return (
        turns,
        credits,
        census(w, doors, readings, mode, 2),
        census(w, doors, advances, 0, 1),
        census(w, doors, repeats, mode, 1),
    )


def census(w, doors, readings, mode, multiple):
    pairs = [
        Counter((s[i], s[j]) for s in readings) for i, j in combinations(range(4), 2)
    ]
    counts = Counter()
    groups = defaultdict(Counter)
    witness = 0
    u = 2 - w
    for s in readings:
        counts.update(R["chains"](s, doors, w)[1])
        groups[s[u], s[w]][s[1]] += 1
        if s[u] == doors[u].index(-1 if u == 0 else 4) and s[w] == doors[w].index(
            -1 if w == 0 else 4
        ):
            witness += doors[1][s[1]] == u
    assert witness == 3 * multiple + mode
    p = E["probabilities"](counts)
    R["chart"](p, *E["geometry"](p), 1)
    deviations = Counter(
        tuple(sorted(g.values())) for g in groups.values() if len(set(g.values())) > 1
    )
    sizes = (2 * multiple, 3 * multiple)
    assert deviations == ({(x - 1, x, x + 1): 2 for x in sizes} if mode else {})
    # Every changed group admits all three doors. Measure the exact integer
    # counts above and separately evaluate the reported log deficit.
    delta = sum(
        t * log(t * len(g) / g.total()) for g in groups.values() for t in g.values()
    ) / len(readings)
    assert abs(delta - abs(mode) * deficit(multiple)) < 1e-14
    return pairs, counts


def deficit(multiple):
    return (
        sum(
            (j - 1) * log((j - 1) / j) + (j + 1) * log((j + 1) / j)
            for j in (2 * multiple, 3 * multiple)
        )
        * 2
        / (55 * multiple)
    )


def check(native=False, record=False):
    books = []
    rows = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    seen = 0
    for row in rows:
        if row["funds"] != 5400:
            continue
        w, doors, words, n, over = E["R"]["replay"](row)
        assert over == 0
        base = E["R"]["trips"](doors, words, n)[81:136]
        for mode in (0, -1, 1):
            readings, schedule, logs = acquire(row, w, doors, base, mode)
            result = score(row, w, doors, readings, schedule, logs, mode)
            if mode == 0:
                baseline = result
            else:
                assert result == baseline
            if native:
                for reverse in (False, True):
                    CP["native"](row, schedule, logs, reverse)
            books.append(
                dict(
                    sites=row["sites"],
                    level=row["level"],
                    priority=row["reverse"],
                    mode=mode,
                    schedule=schedule,
                    words=[b.hex() for b in logs],
                )
            )
            seen += 1
    assert seen == 36
    raw = json.dumps(books, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "bias.json.gz"
    if record:
        assert native
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(
        seen,
        "drives, count 6 or 5 or 7, deficit in nats",
        deficit(2),
        "repeats",
        deficit(1),
        "native",
        native,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Optional --native or --record")
    check(bool(sys.argv[1:]), sys.argv[1:] == ["--record"])
