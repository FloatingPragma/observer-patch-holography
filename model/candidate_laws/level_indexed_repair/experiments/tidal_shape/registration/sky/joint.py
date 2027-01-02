"""Compare simultaneous clock fits on the eight books at opening 1486."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "grant.py"))
BASE = G["BASE"]
MARKS = run_path(str(HERE.parents[3] / "openRSI/clock/returns/packets.py"))["marks"]
PATHS = (
    ((19, 18), (8, 56), (3, 27)),
    ((3, 30), (8, 60), (8, 61), (19, 20)),
    ((19, 22), (8, 66), (21, 34)),
    ((19, 24), (8, 72), (21, 37)),
    ((21, 35), (8, 68), (3, 34)),
    ((19, 16), (8, 50), (3, 24)),
    ((19, 28), (8, 84), (21, 43)),
    ((21, 35), (8, 68), (19, 23)),
)
PAIRS = (
    {3: (166, 0), 19: (250, -19)},
    {3: (238, 0), 21: (236, -169)},
    {19: (6, 0), 21: (4, -3)},
)


def archive():
    t, c, u = (BASE[k] for k in "TCU")
    rows = [
        *t["records"](),
        *c["records"](),
        *u["records"](t),
        *G["R"]["PANEL"]["records"](),
    ]
    raw = decompress((HERE / "grant.jsonl.gz").read_bytes())
    assert sha256(raw).hexdigest() == G["DIGEST"]
    changed = [json.loads(line) for line in raw.splitlines()]
    assert [tuple(r[:6]) for r in changed] == list(G["cases"]())
    assert len(rows) == 992 and len(changed) == 12
    return rows + changed


def contacts(books, marks=None):
    """A local step costs 1, a crossing 2. Ignore outgoing payments to the sink."""
    issues = defaultdict(list)
    incoming = defaultdict(list)
    edges = set()
    for u, word in books.items():
        prior = None
        n = 0
        for j, v in enumerate(word):
            if v < 0:
                if v != -42:
                    issues[u, -v].append(prior)
                continue
            n += 1
            x = (u, n)
            if marks is not None and u not in (19, 21, 40):
                x += (*marks[u][n - 1], v, j)
            if prior is not None:
                edges.add((prior, x, 1))
            incoming[v, u].append(x)
            prior = x
    assert issues.keys() == incoming.keys()
    for k, group in issues.items():
        for a, b in zip(group, incoming[k], strict=True):
            if a is not None:
                edges.add((a, b, 2))
    return edges


def solve(edges, clocks, start):
    """Extend prescribed affine readings to arbitrary other positive gaps."""
    incoming = Counter()
    out = defaultdict(list)
    for a, b, h in edges:
        incoming[b] += 1
        incoming.setdefault(a, 0)
        out[a].append((b, h))
    queue = deque(x for x in incoming if not incoming[x])
    dates = dict.fromkeys(incoming, start)
    while queue:
        x = queue.popleft()
        u, n = x[:2]
        if u in clocks:
            p, c = clocks[u]
            if dates[x] > p * n + c:
                return None
            dates[x] = p * n + c
        for y, h in out[x]:
            dates[y] = max(dates[y], dates[x] + h)
            incoming[y] -= 1
            if incoming[y] == 0:
                queue.append(y)
    if any(incoming.values()):
        return None
    assert all(dates[b] >= dates[a] + h for a, b, h in edges)
    return dates


def compare(books, shift):
    offsets = {19: 2 * shift, 8: 6 * shift, 3: 3 * shift, 21: 3 * shift}
    paths = [tuple((u, n + offsets[u]) for u, n in path) for path in PATHS]
    edges = contacts(books)
    if not all(
        (a, b, 1 if a[0] == b[0] else 2) in edges
        for path in paths
        for a, b in zip(path, path[1:])
    ):
        return None
    result = []
    for pair in PAIRS:
        clocks = {
            u: (10000 * p, 10000 * (c - p * offsets[u])) for u, (p, c) in pair.items()
        }
        dates = solve(edges, clocks, -(10**10))
        result.append(dates is not None)
    return tuple(result)


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = archive()
    assert tuple(rows[48][:6]) == (False, 0, 1, 0, 2, "000")
    fitted = {19: (60, 0), 21: (40, -36), 40: (60, -60)}
    seen = set()
    edges = set()
    counts = Counter()
    for i, row in enumerate(rows):
        if i == 992:
            training = edges.copy()
            dates = solve(training, fitted, -120)
            assert dates is not None
        books = BASE["decode"](row)
        assert set(books) == {3, 8, 10, 19, 21, 23, 38, 40}
        result = compare(books, row[1])
        if i == 48:
            assert result == (True,) * 3
        if result is not None:
            assert all(result)
            counts[sum(i >= k for k in (384, 448, 704, 992))] += 1
        raw, merged = MARKS(row, books)
        if i in (512, 854):
            x, y = (21, 61), (38, 61, 39, 40, 21, 120)
            reduced = contacts(books, merged)
            assert ((x, y, 2) if i == 512 else (y, x, 2)) in reduced
            assert raw[38][60] == (39, 39 if i == 512 else 38)
        key = tuple(bytes(x + 42 for x in books[u]) for u in sorted(books))
        if key in seen:
            continue
        seen.add(key)
        edges.update(contacts(books, raw))
    assert counts == {0: 48, 1: 8, 2: 32, 3: 36}
    print(sum(counts.values()), "path matches with all three pairs feasible")
    assigned = solve(edges, fitted, -120)
    assert assigned is not None
    assert (len(seen), len(edges), len(assigned)) == (836, 20272, 5952)
    assert (min(assigned.values()), max(assigned.values())) == (-120, 6120)
    print(
        len(seen),
        "distinct books across all eight observers,",
        len(assigned),
        "joint entries",
    )
    extra = edges - training
    known = [(a, b, h) for a, b, h in extra if a in dates and b in dates]
    assert (len(extra), len(assigned.keys() - dates.keys()), len(known)) == (104, 30, 7)
    assert all(dates[b] >= dates[a] + h for a, b, h in known)
    changed = [x for x, t in dates.items() if assigned[x] != t]
    assert len(changed) == 1
    (x,) = changed
    assert (x, dates[x], assigned[x]) == ((3, 55, 35, 36, 10, 109), 2133, 2134)
    # A binding chain back to the first old date gives a local certificate.
    chain = [x]
    while True:
        y = chain[-1]
        tight = [a for a, b, h in edges if b == y and assigned[b] == assigned[a] + h]
        assert tight
        chain.append(min(tight))
        if chain[-1] in dates:
            break
    chain.reverse()
    assert [(key[:2], assigned[key]) for key in chain] == [
        ((23, 108), 2128),
        ((23, 109), 2129),
        ((10, 55), 2131),
        ((10, 56), 2132),
        ((3, 55), 2134),
    ]
    assert dates[chain[0]] == 2128
    print("Forced revision at", x, "from", dates[x], "to", assigned[x])
    # Rational margins in the trajectory proof and both example placements.
    assert Q(3, 4) - Q(45, 8 * 24) > Q(1, 2) and Q(7, 18) > Q(1, 3)
    assert (1 + Q(6400**2, 10**15)) ** 2 - 1 < Q(1, 10**7)
    assert 6400 * Q(1, 10**7) < Q(1, 1000)
    assert 2 - Q(1, 4) - 2 * Q(1, 1000) > Q(7, 100)


if __name__ == "__main__":
    check()
