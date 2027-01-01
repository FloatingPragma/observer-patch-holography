"""Eight surveys of observations made by 33 and its three neighbours."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FORK = HERE.parent
SRC = run_path(str(FORK / "source/read.py"))
WORK = run_path(str(FORK / "price.py"))
SITES = SRC["ALL"]
NEAR = SRC["D"]
BUYERS = (33, 96, 38, 0, 64)
LEAVES = (1, 37, 7)
PARENTS = (64, 38, 0)
BITS = (1, 2, 4)
REF = (F(30, 77), F(3, 7), F(4, 11))
DIGEST = "1ae8ab456786094781b8d9537be57be0d9e16fe9afb85ef904ee7f516b2b62f2"


def offers():
    for a, b, c, d, e in (
        (900, 450, 987, 390, 150),
        (901, 450, 987, 390, 150),
        (900, 458, 987, 390, 150),
        (900, 450, 987, 393, 150),
        (900, 450, 987, 390, 174),
    ):
        h = 3 * (b + e) // 8
        vec = (
            3 * a - b - c - d,
            3 * b - a - h,
            2200 * c // 987 - a,
            8 * d // 3 - a,
            8 * e // 3 - h,
        )
        assert min(vec) > 0
        yield vec
    yield (872, 225, 1300, 140, 175)


def acquire(buyers=BUYERS, menu=offers):
    import numpy as np

    A = run_path(str(FORK / "acquire.py"))
    from continuation import reserve, advance_reserved

    rows = []
    for reverse, (books, peers, first, _) in enumerate(SRC["captures"]()):

        def drive(traverse):
            setup, ids = A["setup"](True, bool(reverse))
            assert ids == SITES
            parent = A["Settlement"](setup).advance(reverse=traverse)
            assert parent.settled and all(
                parent.words(i).tobytes() == books[i] for i in ids
            )
            result = []
            orders = list(menu())
            for j, g in enumerate(orders):
                grants = {u: n for u, n in zip(buyers, g, strict=True) if n}
                child = reserve(parent, grants)
                advance_reserved(child, grants, reverse=traverse)
                assert child.settled and not child.remaining
                assert all(child.stock[u] == 1 for u in ids)
                assert child.stock[setup.sink] == 14000000 + sum(g)
                assert np.array_equal(parent.hand, child.hand) == (j + 1 < len(orders))
                suffix = []
                for i in ids:
                    data = child.words(i).tobytes()
                    assert data.startswith(books[i])
                    suffix.append(data[len(books[i]) :].hex())
                result.append(suffix)
                del child
            return result

        rows.append(drive(False))
        assert rows[-1] == drive(True)
        print("Both traversals", reverse, flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


def rates(cut):
    choices = ((F(55, 141), F(7, 18)), (F(987, 2200), F(329, 843)), (F(3, 8), F(1, 3)))
    return tuple(
        pair[int(bool(cut & i))] for i, pair in zip(BITS, choices, strict=True)
    )


def trials(books, peers, first, raw, buyers=BUYERS, menu=offers):
    hand = {
        u: (first[u] + sum(w.count(i) for i in range(3))) % 3 for u, w in books.items()
    }
    cases = []
    orders = list(menu())
    for j, (vec, lines) in enumerate(zip(orders, raw, strict=True)):
        sent = Counter()
        got = Counter()
        fund = dict(zip(buyers, vec, strict=True))
        turns = {}
        rem = []
        for u, line in zip(SITES, lines, strict=True):
            n = fund.get(u, 0)
            issues = 0
            for event in bytes.fromhex(line):
                assert 0 <= event < 6
                if event < 3:
                    assert n > 0 and event == (hand[u] + issues) % 3
                    sent[u, NEAR[u][event]] += 1
                    issues += 1
                    n -= 1
                else:
                    v = peers[u][event - 3]
                    assert v in books
                    got[v, u] += 1
                    n += 1
            assert n == 0
            turns[u], m = divmod(issues, 3)
            if m:
                rem.append((u, m))
        assert sum(x for (_, v), x in sent.items() if v == SRC["X"]) == sum(vec)
        assert {(u, v): n for (u, v), n in sent.items() if v != SRC["X"]} == got
        assert (not rem) == (j + 1 < len(orders))
        if not rem:
            cases.append((vec, got, [turns[u] for u in buyers]))
        else:
            assert rem == [(33, 2), (0, 2)]
            print("One unit short", rem)
    return cases


def work(cut, cases):
    rows = []
    for vec, got, turns in cases:
        b = dict(zip(BUYERS, vec, strict=True))
        for i, leaf, parent in zip(BITS, LEAVES, PARENTS, strict=True):
            if cut & i:
                b[parent] += got[leaf, parent]
        rows.append(list(b.values()) + turns)
    J = WORK["solve"](rows, 5)
    assert J == list(map(list, zip(*J, strict=True)))
    u = J[0][0]
    r = tuple(v / u for v in J[0][1:4])
    assert r == rates(cut)
    assert u * (3 - sum(r)) == 1
    for i, j in product(range(1, 4), repeat=2):
        assert J[i][j] == u * r[i - 1] * r[j - 1] + int(i == j) * r[i - 1]
    return tuple(J[i][j] for i, j in product(range(4), repeat=2))


def actual(books, peers):
    # Test what the centre can infer using just its two newest receipts.
    previous = None
    witnesses = []
    missing = set()

    def availability(i, at, last):
        nonlocal previous
        t = at[33]
        assert t >= 4
        recent = {peers[33][x - 3] for x in books[33][t - 4 : t : 2]}
        for u in [96, 0]:
            assert (u in recent) == (NEAR[u][last[u]] == 33)
        back = NEAR[38][last[38]] == 33
        keep = all(NEAR[u][last[u]] != v for u, v in zip(LEAVES, PARENTS, strict=True))
        if previous and t == previous[0] and previous[1] != back:
            if keep and previous[2]:
                witnesses.append((i - 1, t // 2, previous[3] // 2, at[38] // 2))
        previous = t, back, keep, at[38]
        missing.add((books[33][t - 2 : t], tuple(sorted(recent - {38}))))

    atlas = SRC["catalogue"](
        books, peers, *SRC["funding"](books, peers), on_cut=availability
    )
    assert len(witnesses) == 4968 and witnesses[0] == (4116, 441, 984, 985)
    assert len({key for key, _ in missing}) < len(missing)
    print("Matched 33 prefixes", len(witnesses), witnesses[0])
    ids = SRC["CORE"]
    reduced = Counter()
    for key, n in atlas.items():
        j = 1 << key[ids.index(33)]
        face = tuple(key[ids.index(u)] for u in BUYERS[1:4])
        y = sum(
            i
            for i, u, k in zip(BITS, BUYERS[1:4], face, strict=True)
            if NEAR[u][k] == 33
        )
        free = sum(
            i
            for i, u, p in zip(BITS, LEAVES, PARENTS, strict=True)
            if NEAR[u][key[ids.index(u)]] != p
        )
        assert not j & y
        reduced[j, y, free, face] += n
    return reduced


def panel(reduced, cut):
    full = Counter()
    counts = Counter()
    for (j, y, free, face), n in reduced.items():
        if free & cut == cut:
            full[face, y, j] += n
            counts[j, y] += n
    for (face, y, j), n in full.items():
        assert all(full[face, y, i] == (0 if i & y else n) for i in BITS)
    return counts


def odds(r):
    return tuple(t / (1 - t) for t in r)


def geom(x):
    e1 = sum(x)
    e2 = sum(a * b for a, b in zip(x, x[1:] + x[:1]))
    den = 3 + 2 * e1 + e2
    return den, (2 * e1 + 3 * e2) / den, e2 / den


def law(r):
    x = odds(r)
    den, q, v = geom(x)
    weights = {
        m: prod(a for a, i in zip(x, BITS, strict=True) if m & i) for m in range(7)
    }
    P = {(j, m): w / den for m, w in weights.items() for j in BITS if not m & j}
    assert len(P) == 12 and sum(P.values()) == 1
    assert q == sum(
        n * (3 if m.bit_count() == 2 else m.bit_count()) for (_, m), n in P.items()
    )
    assert v == sum(n for (_, m), n in P.items() if m.bit_count() == 2)
    return P


def match(r, J, P):
    assert P == law(r)
    points = (F(1),) + r
    u = 1 / (3 - sum(r))
    assert J == tuple(
        u * points[i] * points[j] + (points[i] if i == j and i else 0)
        for i, j in product(range(4), repeat=2)
    )
    Gminors = SRC["volumes"](r)
    inward = sum(m.bit_count() * n for (_, m), n in P.items())
    assert inward == sum(Gminors[:3]) - 1 == sum(Gminors[3:6]) - Gminors[-1]
    assert (
        tuple(
            sum(n for (j, m), n in P.items() if (j | m) & h == h)
            for h in (1, 2, 4, 3, 5, 6, 7)
        )
        == Gminors
    )


def certify(books, peers, first, raw):
    cases = trials(books, peers, first, raw)
    costs = {k: work(k, cases) for k in range(8)}
    reduced = actual(books, peers)
    censuses = {}
    totals = []
    for k in range(8):
        cnt = panel(reduced, k)
        total = sum(cnt.values())
        totals.append(total)
        censuses[k] = {a: F(n, total) for a, n in cnt.items()}
        match(rates(k), costs[k], censuses[k])
    print("Net totals", totals)
    return costs, censuses


def mix(r, costs, censuses):
    t = tuple((a - x) / (a - b) for x, a, b in zip(r, rates(0), rates(7), strict=True))
    assert all(0 < y < 1 for y in t)
    wt = {
        k: prod(y if i & k else 1 - y for i, y in zip(BITS, t, strict=True))
        * (3 - sum(rates(k)))
        / (3 - sum(r))
        for k in range(8)
    }
    assert sum(wt.values()) == 1
    J = tuple(sum(w * costs[k][j] for k, w in wt.items()) for j in range(16))
    P = {a: sum(w * censuses[k][a] for k, w in wt.items()) for a in censuses[0]}
    match(r, J, P)
    print("Reference", r, "mix coordinates", t, "Q,V", geom(odds(r))[1:])
    return P


def partitions(a=(0,)):
    if len(a) == 7:
        yield a
    else:
        for j in range(max(a) + 2):
            yield from partitions(a + (j,))


def valuation(x, p):
    n = 0
    a, b = x.numerator, x.denominator
    while a % p == 0:
        a //= p
        n += 1
    while b % p == 0:
        b //= p
        n -= 1
    return n


def classify(P, r):
    x = odds(r)
    a, b, c = x
    dx = (b - c, c - a, a - b)
    assert sum(dx) == 0 and sum(t * d for t, d in zip(x, dx, strict=True)) == 0
    dP = {
        (j, m): q * sum(d / t for t, d, i in zip(x, dx, BITS, strict=True) if m & i)
        for (j, m), q in P.items()
    }
    assert sum(dP.values()) == 0
    assert sum(dP[j, m] for j, m in P if m.bit_count() == 2) == 0
    assert any(z for z in dP.values())
    result = Counter()
    for partition in partitions():
        counts = Counter()
        for (j, m), n in P.items():
            z = partition[m]
            counts[z, 0] += n
            counts[z, j] += n
        for prime in (2, 3):
            if sum(
                dw * valuation(counts[partition[m], 0] / counts[partition[m], j], prime)
                for (j, m), dw in dP.items()
            ):
                result[prime] += 1
                break
        else:
            assert partition == tuple(range(7))
            result["pass"] += 1
    print("First rejecting prime", result)
    assert result.total() == 877
    return result


def orientations(r):
    # Hold one branch fixed at a time and raise the sum of odds at unit rate.
    x = odds(r)
    den, q, v = geom(x)
    target = 2 * v / (1 - v)
    prev = None
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        d = [0] * 3
        d[i] = (target - sum(x) + x[j]) / (x[j] - x[i])
        d[j] = 1 - d[i]
        assert d[k] == 0 and sum(d) == 1
        assert sum(h * (sum(x) - a) for h, a in zip(d, x, strict=True)) == target
        dv = (target - v * (2 + target)) / den
        dq = (2 + 3 * target - q * (2 + target)) / den
        assert dv == 0 and dq == 3 * (2 + target) / den**2 > 0
        if prev is not None:
            assert d != prev
        prev = d
        print("Fixed branch", BUYERS[1 + k], "Q derivative", dq, "odds derivatives", d)


def estimates(q, v):
    A, D = WORK["area"](q, v)
    L = WORK["log_bounds"](F(3, 2))
    WORK["show"]("Area", A)
    WORK["show"]("Gain", (L[0] / D[1], L[1] / D[0]))

    # Machin's identity pi=16 atan(1/5) - 4 atan(1/239).
    def angle(m):
        lo = sum(F((-1) ** j, m ** (2 * j + 1) * (2 * j + 1)) for j in range(16))
        return lo, lo + F(1, 33 * m**33)

    a, b = angle(5)
    c, d = angle(239)
    lo, hi = 16 * a - 4 * d, 16 * b - 4 * c
    u, w = 4 * lo / 3, 4 * hi / 3
    WORK["show"]("Support integral", (u * (1 + q - v), w * (1 + q - v)))
    WORK["show"]("Slope for support integral", (L[0] / w, L[1] / u))
    WORK["show"](
        "Excess over surface", (u * (1 + q - v) - A[1], w * (1 + q - v) - A[0])
    )


def checks():
    if sys.argv[1:]:
        assert sys.argv[1:] == ["--acquire"]
        assert acquire() == decompress((HERE / "masks.gz").read_bytes())
    raw = decompress((HERE / "masks.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    both = [
        certify(w, p, h, a)
        for (w, p, h, _), a in zip(SRC["captures"](), json.loads(raw), strict=True)
    ]
    assert len(both) == 2 and both[0] == both[1]
    costs, censuses = both[0]
    P = mix(REF, costs, censuses)
    assert classify(P, REF) == {2: 873, 3: 3, "pass": 1}
    assert classify(censuses[0], rates(0)) == {2: 871, 3: 5, "pass": 1}
    orientations(REF)
    estimates(*geom(odds(REF))[1:])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    checks()
