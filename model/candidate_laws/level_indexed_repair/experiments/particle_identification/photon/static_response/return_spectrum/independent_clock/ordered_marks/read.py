"""Compare partial-clock intervals and terminal job prices on single native flights."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[2]
OLD = run_path(str(STATIC / "read.py"))


def paths(name):
    return OLD["read_archive"](name)[0]["far/0"]


def intervals(path):
    return [j // 2 for j, station in enumerate(path[:-1]) if station == 0]


def enrol(source):
    # One surplus on this common bipartite mounting pays one edge per service;
    # the motor supplies one tick per two services while its reserve lasts.
    pool = [
        (i, p[1], *a[1:3]) for i, p in enumerate(source) if len(a := intervals(p)) >= 3
    ]
    assert len(source) == 770 and len(pool) == 96
    pairs = [
        (i, j, lag)
        for i, side, a, b in pool
        for j, other, c, d in pool
        if side == other
        for lag in range(1, a - c)
        if d + lag > b
    ]
    assert len(pairs) == 44 and (85, 161, 1) in pairs
    return pairs


def streams(table, pages):
    """Return each observer's paid directions and identify both ends."""
    local = {}
    sent, heard = Counter(), Counter()
    for site, tape in pages.items():
        u = int(site)
        events = []
        for w in bytes.fromhex(tape):
            assert 0 <= w < 6
            if w < 3:
                v = table[u][0][w]
                sent[u, v] += 1
                events.append(("out", v))
            else:
                v = table[u][1][w - 3]
                heard[v, u] += 1
                events.append(("in", v))
        local[u] = events
    assert sent == heard
    return local


def positions(local):
    ticks = 0
    dates = []
    for direction, peer in local[0]:
        if direction == "in" and peer == 6:
            ticks += 1
        elif direction == "out":
            dates.append((peer, ticks))
    assert ticks == 15
    return dates


def read(level, panels):
    name = "small.json.gz" if level == 1 else "books.json.gz"
    raw = json.loads(gzip.decompress((STATIC / name).read_bytes()))
    chart = run_path(str(HERE.parent / "spatial_work/read.py"))["chart"]
    source = paths(name)
    cases = enrol(source)
    out = {}
    for key, row in panels.items():
        index, delay, reverse, parked = map(int, key.split("/"))
        table = chart(raw, reverse)
        local = streams(table, row["books"])
        dates = positions(local)
        assert len(local[6]) == 45 + int(bool(delay))
        motor_out = [peer for action, peer in local[6] if action == "out"]
        assert motor_out == motor_out[:3] * 15 and set(motor_out[:3]) == {0, 12, 13}
        assert motor_out[0] == 0
        motor_in = [peer for op, peer in local[6] if op == "in"]
        assert motor_in == ([0] if delay else [])
        for target in (12, 13):
            assert local[target] == [("in", 6)] * 15
        science = {}
        for u, book in local.items():
            events = [
                (op, v)
                for op, v in book
                if not ((op == "out" and u == 6) or (op == "in" and v == 6))
            ]
            if events:
                science[u] = events
        if delay:
            prefix = source[index]
            finish = [i for i, p in enumerate(prefix[:-1]) if p == 0][2] + 2
            prefix = prefix[:finish]
            assert prefix[-2:] == (0, 6)
            expected = {}
            for u, v in zip(prefix, prefix[1:]):
                expected.setdefault(u, []).append(("out", v))
                expected.setdefault(v, []).append(("in", u))
            assert science == expected
            assert [v for v, t in dates] == [5, 1, 6]
            assert [t for v, t in dates] == [
                delay + k for k in intervals(source[index])[:3]
            ]
        else:
            assert not science and not dates
        capture = [i for i, e in enumerate(local[6]) if e == ("in", 0)]
        assert row["withdrawals"] == ([[1, capture[0]]] if parked else [])
        hits = []
        for bid in row["bids"]:
            after = streams(table, bid)
            hits.append(("in", 6) in after.get(0, []))
        assert hits == [bool(delay and not parked), True]
        out[index, delay, reverse, parked] = tuple(t for v, t in dates)
    assert len(out) == 86
    patterns = set()
    for i, j, lag in cases:
        for rev in (0, 1):
            for parked in (0, 1):
                early = out[i, 1, rev, parked]
                late = out[j, 1 + lag, rev, parked]
                assert late[0] > early[0] and late[1] < early[1] and late[2] > early[2]
                for a, b, c in (early, late):
                    patterns.add((b - a, c - b))
    assert patterns == {(5, 3), (7, 3), (3, 6), (2, 5)}
    assert out[85, 2, 0, 0] == (2, 7, 10) and out[161, 2, 0, 0] == (2, 5, 11)
    return patterns


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(archive) == {"1", "202"}
    for level, panels in archive.items():
        pattern = read(int(level), panels)
    run_path(str(HERE / "period.py"))["bound"](pattern)
    print("172 native exposures, 44 crossed comparisons per mounting and priority.")
    print(
        "At all selected third departures the motor receives the surplus and saves one paid job."
    )
    print("Common wrapped period on a uniform pilot: supremum 5/2, unattained.")
