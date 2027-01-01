"""Sharp unsigned preparation test from the first receipts of three private pairs."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[3]
QUARTER = LAW / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer/choice/trine/quarter"
)
PRIVATE = run_path(str(QUARTER / "completed/public_record.py"))["private"]
J = run_path(str(QUARTER / "joint_answers/read.py"))
V = (1, 2, 5, 6, 7)
A = ((1, -1, 1), (1, 1, 1), (1, -1, -1), (1, 1, -1), (4, 0, 0))


def maximum(f):
    """Worst squared radius and attaining |Z| over all allowed sign assignments."""
    assert len(f) == 5 and min(f) >= 0 and sum(f) == 1
    axes = [(4 * (a + b), 4 * abs(a - b)) for a, b in ((f[1], f[2]), (f[3], f[0]))]
    (hx, dx), (hy, dy) = axes
    limit = min(2 * f[4], hx, hy)
    return max(
        (q*q + sum((h - abs(q - d))**2 for h, d in axes) / F(6), q)
        for q in (F(0), limit, dx, dy) if q <= limit
    )


def dot(row, u):
    return sum(x*y for x, y in zip(row, u, strict=True))


def radius(u):
    z, r, t = u
    return z*z + (r*r + t*t) / F(3)


def check_formula():
    """Independent vertex enumeration for all split counts on six tickets."""
    def cross(a, b):
        return tuple(a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3))

    systems = []
    for ids in combinations(range(5), 3):
        rows = [A[i] for i in ids]
        cofactors = [cross(rows[i-2], rows[i-1]) for i in range(3)]
        det = dot(rows[0], cofactors[0])
        if det:
            systems.append((ids, tuple(zip(*cofactors)), det))
    points = 0
    for tickets in combinations_with_replacement(V, 6):
        counts = tuple(tickets.count(v) for v in V)
        best = -1
        for ids, adj, det in systems:
            for signs in product((-1, 1), repeat=3):
                rhs = [8*counts[i]*s for i, s in zip(ids, signs, strict=True)]
                # Integer numerators of 6 det times the trial coordinates.
                z, r, t = u = tuple(dot(row, rhs) for row in adj)
                if all(abs(dot(a, u)) <= 8*b*abs(det) for a, b in zip(A, counts, strict=True)):
                    best = max(best, F(3*z*z + r*r + t*t, 3*(6*det)**2))
        assert maximum(tuple(F(n, 6) for n in counts))[0] == best
        points += 1
    assert points == 210


def read(lab):
    """Decode pairs and buyer separately, before comparing to the writer's labels."""
    pair, buyer = {}, {}
    root = str(lab["root"])
    for key, books in lab["records"].items():
        v, x, order, setting = map(int, key)
        w, y = PRIVATE(lab, books)
        assert (w, y) == (J["Q"]["rotate"](v) if order else v, x)
        sign = J["R"]["observe"](bytes.fromhex(books[root]))
        assert sign == (-1)**(y.bit_count() + (w & setting).bit_count())
        if not order:
            assert (w, y) == pair.setdefault((v, x), (w, y))
            buyer[v, x, setting] = sign
    assert len(pair) == 64 and len(buyer) == 512 and len(lab["records"]) == 1024
    return pair, buyer


def compare(pair, buyer, pool):
    n = len(pool)
    masses = Counter(pair[ticket][0] for ticket in pool)
    assert set(masses) <= set(V)
    f = tuple(F(masses[v], n) for v in V)
    answers = tuple(F(sum(buyer[v, x, s] for v, x in pool), n) for s in range(8))
    z, left, right, d, m, b, c, h = answers
    u = z, left - right, m - h
    counts = Counter(pair[ticket] for ticket in pool)
    for v, parity in product(V, (0, 1)):
        assert len({counts[v, x] for x in range(8) if x.bit_count() % 2 == parity}) == 1
    w = tuple(F(sum((-1)**x.bit_count() * counts[v, x] for x in range(8)), n) for v in V)
    ok = d == 0 and b == c
    assert ok == all(8*a == dot(row, u) for a, row in zip(w, A, strict=True))
    if ok:
        assert radius(u) <= maximum(f)[0]
    return f, answers, ok, radius(u)


def control(copies):
    """Use 1 or 2 copies of each orientation, adding a fair split 7 in case 2."""
    pool = [(v, x) for v, x in product(V[:4], range(8))
            if (x.bit_count() % 2 == 1) == (v in (1, 5))]
    return pool if copies == 1 else pool * 2 + [(7, x) for x in range(8)]


def pooled(pair, buyer):
    """Check the half-batches with their actual signs."""
    for n, top in ((5, F(64, 75)), (6, F(20, 27)), (7, F(160, 147)), (8, 1)):
        maxima = []
        for cuts in combinations(range(1, n), 4):
            widths = tuple(F(b-a, n) for a, b in zip((0, *cuts), (*cuts, n), strict=True))
            maxima.append(maximum(widths)[0])
        assert max(maxima) == top
        if n == 8:
            assert len(maxima) == 35 and maxima.count(1) == 9
    group = []
    for counts, last in (((1, 2, 3, 1, 1), 1), ((1, 3, 2, 1, 1), -1)):
        pool = [(v, x) for v, n, sign in zip(V, counts, (-1, 1, -1, 1, last), strict=True)
                for x in range(8) if (-1)**x.bit_count() == sign for _ in range(n)]
        f, _, ok, _ = compare(pair, buyer, pool)
        assert not ok and maximum(f) == (1, F(1, 4))
        group.extend(pool)
    f, m, ok, sq = compare(pair, buyer, group)
    assert (m[0], m[1]-m[2], m[4]-m[7]) == (0, F(7, 4), F(3, 4))
    assert ok and (sq, 0) == maximum(f) == (F(29, 24), 0)


def check():
    check_formula()
    pools = J["pools"]()
    labs = J["SRC"]["A"]["archive"]()
    assert [lab["root"] for lab in labs] == [1028, 32674306, 32674306]
    for lab in labs:
        pair, buyer = read(lab)
        pooled(pair, buyer)
        for key, pool in pools.items():
            for tickets in (pool, J["SRC"]["opposite"](pool)):
                f, _, ok, sq = compare(pair, buyer, tickets)
                q = {0: 1, "T": F(1, 4)}.get(key, F(1, 2))
                assert maximum(f) == (1, q)
                assert ok == (key not in ("slow2", "slow3"))
                if ok:
                    assert sq == (F(2, 3) if key in ("slow0", "slow1") else 1)
        for copies, expected, hits in ((1, F(4, 3), 16), (2, F(64, 75), 36)):
            tickets = control(copies)
            f, means, ok, sq = compare(pair, buyer, tickets)
            assert ok and sq == expected == maximum(f)[0]
            assert f[-1] == (0 if copies == 1 else F(1, 5))
            assert (1 + means[1]) * len(tickets) / 2 == hits
    print("Private calibration: 3,072 trials, 60 signed pools, both controls, 210 vertex checks")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
