"""Two arm lengths from receipt comparisons, with a remote check at both ends."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE / "mount.py"))
Books = run_path(str(HERE.parents[1] / "interval_clock" / "books.py"))["Books"]
DIGESTS = {
    "whole": "69c6345e4df56e77020d9f074e8ac8814031c14c07de0c4f2cb8cc83661c455a",
    "reverse": "49de899b78403ad85f81bb87fecea6902549fbf23756f7fa3744666bd67172c6",
    "patch": "bdb5886eafe9d08e568875bec9a6f7e437339557c5dcd6b315b677a26e694dc2",
    "thin": "1bb31f84f566057c648bccbf5a4c9479182d984ed7ce05c9cf9f9dd76ce2e059",
}


def load(key):
    raw = gzip.decompress((HERE / (key+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[key]
    data = json.loads(raw)
    level, origin, reverse, stock = MOUNT["CASES"][key]
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["options"] == dict(level=level, seed=78191, placement=1,
                                   reverse_priority=reverse, stock=stock)
    assert MOUNT["enrol"](Books(data).graph, origin) == data["lines"]
    return data


def complete_cycles(book, start, stop):
    """Count complete close-to-close intervals inside the two ticket cuts."""
    a, left = start
    b, right = stop
    if book.stamp(a, b, 3*right) < 3*left:
        return None
    counts = Counter()
    for u, last in book.past(b, 3*right).items():
        upper = last//3
        first = upper+1
        while first > 1 and book.stamp(a, u, 3*(first-1)) >= 3*left:
            first -= 1
        if first < upper:
            counts[u] = upper-first
    return counts


def bracket(reports, event, reader):
    """Last remote close known here and first remote close reporting this event."""
    station, k = event
    local, remote = reports[station, reader]
    if 3*k > len(local):
        return None
    last = local[3*k-1]//3
    back = next((i for i, seen in enumerate(remote[2::3], 1) if seen >= 3*k), None)
    if not last or back is None:
        return None
    assert last < back
    return last, back


def spans(reports, start, stop, reader):
    before = bracket(reports, start, reader)
    after = bracket(reports, stop, reader)
    if before and after:
        return after[0]-before[0], after[1]-before[1]
    return None


def predict(count, first):
    if count is None or first <= 0 or count <= 0:
        return None
    q, remainder = divmod(count, first)
    return q if not remainder else "inconsistent"


def observe(data):
    reports = {(u, tip): (a, b) for u, tip, a, b in data["monitors"]}
    assert len(reports) == 20
    book = Books(data)
    local, rows = {}, {}
    for index, line in enumerate(data["lines"]):
        for i, n, m in product((5, 6), range(1, 6), range(-2, 3)):
            if abs(m) > n:
                continue
            start = line[7], i
            stop = line[7+2*m], i+n
            counts = complete_cycles(book, start, stop)
            count = None if counts is None else sum(counts[u] for u in line)
            if not m and not index:
                local[i, n] = counts
            left, right = (spans(reports, start, stop, tip) for tip in (line[0], line[-1]))
            rows[index, i, n, m] = count, left, right
    return rows, local


def same_station(a, b):
    if a is None or b is None:
        return None
    return sum(a[u]*b[u] for u in a)


def expected(a, b):
    return a*b + sum(3*r*(a-r)*(b-r) for r in range(1, min(a, b)))


def scores(rows, local):
    stats = Counter()
    arms = [[], []]
    for (arm, i, n, m), (size, left, right) in rows.items():
        stats["intervals"] += 1
        stats["no_path"] += size is None
        stats["line"] += size == n*n-m*m
        stats["left"] += left == (n-m, n+m)
        stats["right"] += right == (n+m, n-m)
        stats["complete"] += size == n*n-m*m and left == (n-m, n+m) and right == (n+m, n-m)
        reply = predict(size, right[0]) if right else None
        if reply is not None:
            stats["answers"] += 1
            stats["correct"] += reply == right[1]
        arms[arm].append((size, left, right))
    for (a, l, _), (b, _, r) in product(*arms):
        stats["pairs"] += 1
        if a is not None and b is not None and l and r:
            stats["scored"] += 1
            stats["product"] += a*b == l[0]*l[1]*r[0]*r[1]
            stats["positive"] += a > 0 and b > 0
    for i, a, b in product((5, 6), range(1, 6), range(1, 6)):
        stats["same"] += same_station(local[i, a], local[i, b]) == expected(a, b)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for name in DIGESTS:
        results, counts = observe(load(name))
        print(name, dict(scores(results, counts)))
