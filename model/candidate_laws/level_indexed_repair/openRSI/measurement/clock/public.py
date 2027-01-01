"""Recover a correlated two-write reading from separate public questions."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).with_name("effects.py")))
P = E["P"]
M = run_path(str(P["QUARTER"] / "joint_answers/balance/split_meter/read.py"))
J, V = P["J"], P["V"]


def rank(rows):
    """Rational rank using integer elimination."""
    basis = {}
    for row in rows:
        for j in range(len(row)):
            x = row[j]
            if x == 0:
                continue
            if j not in basis:
                basis[j] = row
                break
            r = basis[j]
            row = tuple(r[j]*u-x*v for u, v in zip(row, r, strict=True))
    return len(basis)


def lower():
    # Odd moments on splits 1,2,7. The fourth reading is minus the sum.
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)]
    columns = [tuple(x*y for x in a for y in b) for a, b in product(e, repeat=2)]
    targets = [tuple(3*u+3*v+2*w for u, v, w in zip(
        columns[4*j+3], columns[12+j], columns[15], strict=True)) for j in range(3)]
    assert rank(targets) == 2
    assert rank([columns[i] for i in (3, 7, 12, 13, 15)] + targets) == 5
    assert all(rank(rows + tuple(targets)) > rank(rows) for rows in combinations(columns, 4))


def records(lab, saved):
    sensor, straight = M["read"](lab, saved)
    out = {}
    for v, x in product(V, range(8)):
        def product_sign(y):
            return (-1)**y.bit_count()

        s = [product_sign(straight[v, x, j]) for j in range(8)]
        assert s[3] == -sum(s[:3]) == s[0]*s[1]*s[2]
        # Two complementary requests in the randomized calibration operation.
        q = []
        for i in (1, 2):
            pair = [1-2*product_sign(i & (sensor[v, x, c] ^ c)) for c in (0, 7)]
            assert sum(pair) % 2 == 0
            q.append(sum(pair)//2)
        chi = (-1-sum(q), q[1], q[0])
        assert chi == tuple(t*s[3] for t in s[:3])
        out[v, x] = (tuple(s[:3]), s[3], chi)
    return out


def verify_pair(first, second):
    a, d, u = first
    b, h, v = second
    # Z,D and L,D plus D,D recover R,D. Similarly in the other order.
    ah = (a[0]*h, a[1]*h, -d*h-a[0]*h-a[1]*h)
    db = (d*b[0], d*b[1], -d*h-d*b[0]-d*b[1])
    actual = E["combine"](a, b)
    for j in range(3):
        forecast = F(2+a[j]+b[j], 6) + F(
            3*(d+h+ah[j]+db[j]) + 2*d*h + u[j]*h + d*v[j], 48)
        assert forecast == actual[j]


def compare_positions(lab, saved):
    """A separate calibration with all paired requests, using the three received signs."""
    sensor, _ = M["read"](lab, saved)
    pools = J["pools"]()
    opposite = J["SRC"]["opposite"]
    z = tuple(pools[0]) + tuple(opposite(pools[0]))
    l = tuple(pools[1]) + tuple(opposite(pools[1]))
    # Score every subset of doors for every request. The result on each instruction
    # can be multiplied across a pair because the two requests are independent.
    scores = {}
    for v, x in product(V, range(8)):
        a = [sensor[v, x, c] ^ c for c in range(8)]
        scores[v, x] = [F(sum((-1)**(h & code).bit_count() for code in a), 8)
                        for h in range(8)]
        assert scores[v, x] == [int(h & v == h) for h in range(8)]
    for left, right, tied in ((z, l, False), (l, z, False), (z, z, False), (z, z, True)):
        pairs = Counter(zip(left, right, strict=True) if tied else product(left, right))
        features = Counter()
        for (a, b), n in pairs.items():
            features[tuple(scores[a]), tuple(scores[b])] += n
        moments = [F(sum(n*x[i]*y[j] for (x, y), n in features.items()), pairs.total())
                   for j, i in product(range(8), repeat=2)]
        observed = {
            k: sum((-1)**(h ^ k).bit_count()*moments[h] for h in range(64) if h & k == k)
            for k in range(64)}
        a, b = M["distribution"](left), M["distribution"](right)
        for i, j in product(range(8), repeat=2):
            expect = a.get(i, 0)*(int(i == j) if tied else b.get(j, 0))
            assert observed[i+8*j] == expect
        assert sum(observed[i+8*i] for i in V) == (
            1 if tied else sum(a[i]*b[i] for i in V))


def check():
    lower()
    archived = J["SRC"]["archive"](M["HERE"] / "books.json.gz", M["DIGEST"])
    old = J["SRC"]["A"]["archive"]()
    assert len(archived) == len(old) == 3
    for lab, saved in zip(old, archived, strict=True):
        assert lab["mount"] == saved["mount"]
        compare_positions(lab, saved)
        table = records(lab, saved)
        assert len(table) == 40
        for pair in product(table.values(), repeat=2):
            verify_pair(*pair)
    print("7 paired public questions. All 4,800 ordered pairs checked, 1,820 rank exclusions.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
