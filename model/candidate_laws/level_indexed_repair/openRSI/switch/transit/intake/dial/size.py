"""Dimension and frequency tests for one uninterrupted three-sector clock."""

from collections import Counter, defaultdict
from math import gcd
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent / "compare.py"))
CLOSE = TEST["CLOSE"]
add, reduce = CLOSE["add"], CLOSE["reduce_row"]
R, Z = TEST["step"], TEST["z"]
# Changes from a uniform one per directed contact. Here R=2.
ENDPOINTS = {
    -1: {(83, 110): -1, (85, 58): 2, (110, 83): -1},
    3: {
        (37, 58): 1,
        (58, 37): -1,
        (83, 114): -1,
        (85, 58): -1,
        (110, 83): 6,
        (110, 147): -1,
        (114, 83): -1,
        (114, 85): -1,
        (114, 151): -1,
        (147, 110): -1,
        (147, 184): 1,
        (151, 114): -1,
        (184, 147): 1,
    },
}


def weak(z, pred, succ, edges, path, root):
    """Check weak inequalities only at the excluded extremes of the open range."""
    shifts = ENDPOINTS[z]

    def price(pair):
        return 1 + shifts.get(pair, 0)

    assert all(price(pair) >= 0 for pair in shifts)
    assert sum(v * price(u) for u, v in R.items()) == 2
    assert sum(v * price(u) for u, v in Z.items()) == 2 * z
    delta = {e: sum(v * price(u) for u, v in d.items()) for e, d in path.items()}
    # Assign one unknown origin to each equality component, including single events.
    groups = {e: root.get(e, e) for e in pred}
    start = dict.fromkeys(groups.values(), 0)
    pending = {e: len(prior) for e, prior in pred.items()}
    order = [e for e, d in pending.items() if not d]
    for e in order:
        for f in succ[e]:
            pending[f] -= 1
            if not pending[f]:
                order.append(f)
    assert len(order) == len(pred)
    for _ in range(len(start) + 1):
        changed = False
        for e in order:
            for a in pred[e]:
                low = start[groups[a]] + delta.get(a, 0) - delta.get(e, 0)
                if start[groups[e]] < low:
                    start[groups[e]] = low
                    changed = True
        if not changed:
            break
    assert not changed
    date = {e: start[g] + delta.get(e, 0) for e, g in groups.items()}
    assert all(date[e] >= date[a] for e in pred for a in pred[e])
    assert all(date[b] - date[a] == price((a[0], b[0])) for a, b in edges)


def dates(panel):
    pred, succ, rc, edges = TEST["register"](panel)
    basis = {}
    path, root = CLOSE["forest"](edges, basis)

    def gap(u, i, j):
        a, b = rc[u, i], rc[u, j]
        assert root[a] == root[b]
        return add(path[b], path[a], -1)

    def check(d, n, shift):
        assert not reduce(add(add(d, R, -n), Z, -shift), basis)

    check(gap(110, 21, 22), 1, 0)
    check(gap(110, 29, 30), 1, 1)
    check(add(gap(56, 35, 36), gap(83, 21, 22)), 3, -1)
    assert reduce(Z, basis)
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))
    for z in (-1, 3):
        weak(z, pred, succ, edges, path, root)
    CLOSE["fit"](
        pred,
        succ,
        edges,
        path,
        root,
        {(83, 114): -7500, (110, 83): 20000, (114, 85): -5000, (114, 151): -7500},
        signs=(1,),
    )
    for u, first, cut, last in ((0, 149, 231, 234), (5, 155, 257, 260)):
        events = sorted(i for v, i in rc if v == u)
        assert (events[0], events[-1]) == (first, last)
        grid, tail = {}, {}
        for i in events:
            d = gap(u, first, i)
            n, r = divmod(sum(d.values()), 2)
            assert r == 0
            check(d, n, int(i > cut))
            target = grid if i <= cut else tail
            assert n not in target
            target[n] = i - first
        assert (len(grid), max(grid)) == ((51, 81) if u == 0 else (53, 80))
        assert list(tail) == ([101, 110, 130] if u == 0 else [110, 124, 129])
        yield u, grid, tail


def fits(points, m, s):
    """m positions, sector s added per wrap. Values of the fixed decoder."""
    read = {}
    for t, a in points:
        k, j = divmod(t, m)
        offset = (a - k * s) % 3
        if read.setdefault(j, offset) != offset:
            return False
    return True


def cost(book):
    """All shorter positive delays have two distinct sector changes."""
    changes = defaultdict(set)
    for a, b in combinations(sorted(book), 2):
        changes[b - a].add((book[b] - book[a]) % 3)
    m = next(d for d in range(1, max(book) + 2) if len(changes[d]) < 2)
    assert len(changes[m]) == 1
    s = next(iter(changes[m]))
    assert fits(book.items(), m, s)
    return m, s


def bandwidth(m, compatible):
    """Only integer residues, gcd orbits and lift counts enter these checks."""
    assert len(compatible) == m - 62
    if m == 74:
        forbidden = {15, 18, 48, 37}
        assert not forbidden & {(x - y) % m for x in compatible for y in compatible}
        assert {pow(15, i, m) for i in range(36)} == {
            x for x in range(m) if gcd(x, m) == 1
        }
        assert 18 * 15 % m == 48
        # A non-singleton support cannot have constant Fourier magnitude.
        for n in range(2, len(compatible) + 1):
            for support in combinations(compatible, n):
                mult = Counter((x - y) % m for x in support for y in support if x != y)
                assert 1 in mult.values()
        q, numerator, shift = 3, 1, 25
    else:
        assert m == 77 and 2 * len(compatible) + 1 <= m
        # When 2z is odd the divided trace is an odd integer at every bin.
        surviving = []
        for t in (-1, 1, 3, 5):
            orbits = defaultdict(set)
            for k in range(m):
                orbits[gcd(2 * k - t, 2 * m)].add(k)
            for orbit in orbits.values():
                if orbit <= compatible:
                    surviving.append((t, orbit))
        assert surviving == [(5, {41})]
        q, numerator, shift = 2, 5, 41
    # The lifted frequencies are L/m with L divisible by q.
    lifted = [q * ((j * pow(q, -1, m)) % m) for j in range(m)]
    assert shift in compatible and max(lifted) - min(lifted) == q * (m - 1)
    for j, ell in enumerate(lifted):
        assert (
            ell % m == j
            and ell % q == 0
            and (numerator * (ell // q) - shift * j) % m == 0
        )


def clock(u, grid, tail):
    m, s = cost(grid)
    assert (m, s) == ((74, 0) if u == 0 else (77, 0))
    assert {h % 3 for h in grid.values()} == {0, 1, 2}

    def extend(z):
        return list(grid.items()) + [(t + z, k) for t, k in tail.items()]

    assert [z for z in (0, 1, 2) if fits(extend(z), m, s)] == ([] if u == 0 else [1])
    costs = [cost(dict(extend(z))) for z in (0, 1, 2)]
    assert costs == (
        [(92, 0), (80, 1), (80, 1)] if u == 0 else [(79, 0), (77, 0), (78, 0)]
    )
    assert (13 * 1315) % m == 1 and (13 * 5698) % m == 0
    assert fits(extend(13), m, s)
    bandwidth(m, {i for i in range(m) if fits(extend(i), m, s)})
    print(u, "prefix", m, "complete at 0, 1, 2", costs)
    return tuple(grid.items()), tuple(tail.items())


def extended(panel):
    """Check the second reader's test and the same interior date witness."""
    expand = run_path(str(HERE / "edge.py"))["expanded"]
    pred, succ, rc, edges, _ = expand(panel)
    pivots = {}
    path, root = CLOSE["forest"](edges, pivots)
    for u, i, j, n, b in (
        (186, 7, 8, 1, 0),
        (186, 13, 14, 56, 1),
        (110, 21, 22, 1, 0),
        (110, 29, 30, 1, 1),
    ):
        a, c = rc[u, i], rc[u, j]
        assert root[a] == root[c]
        error = add(add(add(path[c], path[a], -1), R, -n), Z, -b)
        assert not reduce(error, pivots)
    CLOSE["fit"](
        pred,
        succ,
        edges,
        path,
        root,
        {(83, 114): -7500, (110, 83): 20000, (114, 85): -5000, (114, 151): -7500},
        signs=(0, 1),
    )


def main():
    source = TEST["R"]["LOOPS"]
    for file, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (file + ".json.gz")).read_bytes()).hexdigest() == digest
    cases = list(TEST["R"]["H"]["panels"]())
    assert len(cases) == 8
    left, right = [[clock(*item) for item in dates(cases[i])] for i in (2, 6)]
    assert left == right
    for i in (2, 6):
        extended(cases[i])
    print("Both priorities. Sharp range -1 < z < 3, fast lift at 1/1315.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
