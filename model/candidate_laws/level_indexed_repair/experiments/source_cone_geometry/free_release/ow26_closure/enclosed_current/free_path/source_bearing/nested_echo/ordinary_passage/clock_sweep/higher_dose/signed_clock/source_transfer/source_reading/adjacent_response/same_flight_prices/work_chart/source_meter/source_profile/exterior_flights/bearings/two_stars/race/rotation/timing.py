"""Integer bounds using only comparisons between receipts on one book."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIXED = run_path(str(HERE / "fixed.py"))
SIX = {
    (0, 7, 0): 6,
    (3, 0, 3): 2,
    (3, 8, 3): 4,
    (3, 10, 25): 2,
    (7, 18, 7): 2,
    (10, 3, 0): 2,
    (19, 8, 21): 8,
    (21, 8, 3): 4,
    (21, 36, 21): 4,
    (21, 38, 21): 4,
    (21, 38, 23): 2,
    (23, 40, 23): 2,
    (25, 10, 23): 2,
    (38, 23, 10): 4,
    (40, 23, 38): 2,
    (40, 65, 42): 2,
    (42, 25, 42): 6,
    (57, 36, 59): 6,
    (59, 36, 21): 6,
    (65, 42, 65): 2,
    (65, 92, 65): 4,
    (92, 65, 42): 2,
    (92, 127, 92): 8,
    (92, 127, 94): 6,
    (127, 94, 67): 2,
    (127, 164, 127): 4,
}
# Each tuple is the complete sequence of donors after opening A.
# Compare two runs with identical first or identical second intervals.
PLAIN = (((40,), (42,)),)
FULL = (
    ((127,), (94,)),
    ((59,), (166, 59)),
    ((7, 129, 36), (7, 166, 36)),
    ((92,), (166, 92)),
)
SIX_PAIRS = (((42,), (94,)), ((92,), (166, 92)))


def turns(w):
    # w starts one contact before the first receipt. Each departure has
    # one wait from the arrival, then one directed flight to its next stop.
    return zip(w, w[1:], w[2:])


def duration(w, table):
    return sum(1 + table.get(turn, 0) for turn in turns(w))


def observe(path, books, marks):
    a, b, c = [j for j, h in enumerate(path) if j and h == 65][:3]
    return (
        books["65"][:10],
        tuple(marks[:3]),
        tuple(path[a - 1 : b + 1]),
        tuple(path[b - 1 : c + 1]),
    )


def tables(record):
    local, marks, p, later = record
    assert later[-2] == 42
    first = (p[0], p[-2])
    assert (first, local) in {((40, 92), "0300050104"), ((92, 40), "0500030104")}
    bit = marks[1] >= 56
    u, v = duration(p, FIXED["UNIFORM"]), duration(later, FIXED["UNIFORM"])
    x, y = duration(p, FIXED["BIT"]), duration(later, FIXED["BIT"])
    return u == v, (x, y) == (
        12 if first[0] == 40 else 38 if bit else 6,
        8 if bit else 34,
    )


def bound(records, pairs, forced, n, registered=False):
    net = Counter()
    for left, right in pairs:
        w, m, p, later = records[left]
        v, k, a, b = records[right]
        assert w == v and (not registered or m == k)
        # The identical reference gap removes any change of units.
        assert (p == a) != (later == b)
        x, y = (later, b) if p == a else (p, a)
        if len(x) < len(y):
            x, y = y, x
        net.update(turns(y))
        net.subtract(turns(x))
    edge = Counter()
    for (_, i, j), c in net.items():
        edge[i, j] += c
    assert +net == {forced: 1} and not +edge and sum(edge.values()) == -n
    print(forced, "must pay for", n, "flights and", (-net).total(), "other waits")


def proof(records):
    bound(records, PLAIN, (65, 42, 65), 32)
    bound(records, FULL, (65, 92, 65), 10, True)
    bound(records, SIX_PAIRS, (92, 127, 92), 8, True)
    for table, n in [(FIXED["UNIFORM"], 32), (FIXED["BIT"], 10), (SIX, 8)]:
        assert max(table.values()) == n and min(table.values()) >= 0
