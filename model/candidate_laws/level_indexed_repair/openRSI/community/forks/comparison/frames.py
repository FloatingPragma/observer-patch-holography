"""Test the joint contact counts of observers 33 and 38."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calls.py"))
D = C["D"]
RATES = (F(1, 3), F(1), F(23, 12))
N = (123, 1357, 81)


EXTENDED = (123, 33041, 81)


def policy(name):
    assert name in ("D1", "D47")
    payments = C["policy"]("D2")
    payments[37] = (
        [1, 0]
        if name == "D1"
        else [int(i < k) for k in (7, 6) for _ in range(47) for i in range(20)]
    )
    return payments


def acquire(name, periods):
    return C["acquire"]([name], [periods], policy)


DIGEST = "87984093fdc5220e4221398c0731abeedec4d520fbb19bbe490772bb5f36237a"
# Positive orientation is away from 33.
EDGES = ((33, 96), (33, 38), (33, 0), (38, 35), (38, 37))
SITES = (33, 96, 38, 0, 35, 37)
TIPS = (96, 0, 35, 37)
PARENT = (33, 33, 38, 38)


def second(peers, row, start, replies):
    # Each entry from 33 begins a new call to 38. Within that call
    # a receipt from either child is necessarily a return.
    book = bytes.fromhex(row[1][C["SITES"].index(38)])
    children = (35, 37)
    assert D[38] == children + (33,)
    assert all(D[u][start[u] - 1] != 38 for u in children)
    latest = {u: False for u in children}
    back = {u: [] for u in children}
    t = 0

    def incoming():
        assert book[t] >= 3
        return peers[38][book[t] - 3]

    observed = []
    for bit in replies:
        assert incoming() == 33
        t += 1
        while True:
            assert book[t] < 3
            door = D[38][book[t]]
            t += 1
            if door == 33:
                break
            latest[door] = t < len(book) and incoming() == door
            back[door].append(int(latest[door]))
            if not latest[door]:
                break
            t += 1
        assert (door == 33) == bool(bit)
        observed.append((door, latest[35], latest[37]))
    assert observed[-1] == (37, False, False) and start[38] == 2
    assert t == len(book) or incoming() == 33
    return observed, back


def census(words, extra):
    left, middle, right = words
    a, b, c = map(len, words)
    assert gcd(b, a * c) == 1 and gcd(a, c) == 3 and len(extra) == b
    mult = Counter(extra)
    results = Counter()
    for j, h in enumerate(C["ARMS"]):
        for phase in range(3):
            counts = Counter(left[phase::3])
            others = Counter(right[(phase - int(j < 2)) % 3 :: 3])
            for i, (k, u, v), right_bit in product(counts, mult, others):
                if (i, k == 33, right_bit)[j]:
                    continue
                results[h, k, i, right_bit, int(u), int(v)] += (
                    counts[i] * others[right_bit] * mult[k, u, v]
                )
    assert sum(results.values()) == sum(
        (len(w) - sum(w)) * (lcm(a, b, c) // len(w)) for w in words
    )
    return results


def inverse(mat):
    n = len(mat)
    return C["A"]["WORK"]["solve"](
        [list(v) + [int(i == j) for j in range(n)] for i, v in enumerate(mat)], n
    )


def det(mat):
    if not mat:
        return F(1)
    return sum(
        (-1) ** i * x * det([v[:i] + v[i + 1 :] for v in mat[1:]])
        for i, x in enumerate(mat[0])
    )


def sub(mat, rows, cols):
    return [[mat[i][j] for j in cols] for i in rows]


def model(rates):
    # Keep both centers. Eliminate only the four outer subtrees.
    diag = dict(zip(TIPS, (1 / r for r in rates), strict=True))
    L = [
        [
            diag.get(i, 3) if i == j else -int((i, j) in EDGES or (j, i) in EDGES)
            for j in SITES
        ]
        for i in SITES
    ]
    W = inverse(L)

    def w(i, j):
        return W[SITES.index(i)][SITES.index(j)]

    return [[w(a, c) - w(a, d) - w(b, c) + w(b, d) for a, b in EDGES] for c, d in EDGES]


def lists(rates):
    # Enumerate the two last doors and whether each tip last paid inward.
    weights = {}
    for h, k, tips in product(D[33], D[38], product((0, 1), repeat=4)):
        if h == 38 and k == 33:
            continue
        if any(t and i in (h, k) for i, t in zip(TIPS, tips, strict=True)):
            continue
        weights[h, k, *tips] = prod(
            r if t else 1 - r for r, t in zip(rates, tips, strict=True)
        )
    return {row: v / sum(weights.values()) for row, v in weights.items()}


def path(row):
    # For each target edge, trace its endpoints to the common exterior.
    h, k, *tips = row
    toward = {33: h, 38: k}
    toward.update(
        {u: p if t else 136 for u, p, t in zip(TIPS, PARENT, tips, strict=True)}
    )

    def visit(u, i, j):
        seen = set()
        while u != 136:
            assert u not in seen
            seen.add(u)
            v = toward[u]
            if (u, v) == (i, j):
                return 1
            if (v, u) == (i, j):
                return -1
            u = v
        return 0

    mat = [[visit(a, i, j) - visit(b, i, j) for a, b in EDGES] for i, j in EDGES]
    assert all(
        mat[i][i] == int(toward[a] == b or toward[b] == a)
        for i, (a, b) in enumerate(EDGES)
    )
    return mat


def pair(c, i, j):
    return c[1 << i] * c[1 << j] - c[1 << i | 1 << j]


def triple(c, i, j, k):
    a, b, d = (c[1 << p] for p in (i, j, k))
    return (
        c[1 << i | 1 << j | 1 << k]
        - a * b * d
        + a * pair(c, j, k)
        + b * pair(c, i, k)
        + d * pair(c, i, j)
    )


def hermitian(c, G):
    # Put the shared edge in slot 1. Divide each extra row and column
    # by the modulus of its overlap with that edge and fix its phase.
    w = [F(1)] * 3 + [pair(c, 1, j) for j in (3, 4)]
    assert min(w) > 0
    R = [row[:] for row in G]
    for j in (3, 4):
        R[j][j] = c[1 << j] / w[j]
        R[1][j] = R[j][1] = F(1)
        for i in (0, 2):
            t = triple(c, 1, i, j) / (2 * G[1][i] * w[j])
            assert t * t == pair(c, i, j) / w[j]
            R[i][j] = R[j][i] = t
    R[3][4] = R[4][3] = triple(c, 1, 3, 4) / (2 * w[3] * w[4])
    square = pair(c, 3, 4) / (w[3] * w[4])
    imag2 = square - R[3][4] ** 2
    assert imag2 >= 0
    for mask, value in c.items():
        indices = [i for i in range(5) if mask & (1 << i)]
        m = det(sub(R, indices, indices))
        if mask & 24 == 24:
            m -= imag2 * det(sub(R, indices[:-2], indices[:-2]))
        assert m * prod(w[i] for i in indices) == value, (mask, m)
    return imag2 / square


def tolerance(c):
    # T = mean mark count, V = all 3 marked, H = mean count given 37.
    T = sum(c[1 << i] for i in range(3))
    V, b = c[7], c[16]
    H = sum(c[16 | 1 << i] for i in range(3)) / b

    def defect(e):
        return V - e - (T - H + 2 * e) * (H - e) ** 2 / 4

    assert T > H > 0 and 2 * (T + F(6, 100)) < 3 * (H - F(6, 100))
    assert H < 2 and b + T - H + F(12, 100) < 1
    assert defect(F(5, 100)) > 0 > defect(F(6, 100))
    lo, hi = 5000000, 6000000
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if defect(F(mid, 10**8)) > 0:
            lo = mid
        else:
            hi = mid
    assert defect(F(lo, 10**8)) > 0 >= defect(F(hi, 10**8))
    print("T V H b", T, V, H, b, "minimax error in 1e-8", lo, hi)
    return lo


def multiply(*args):
    result = args[0]
    for B in args[1:]:
        result = [
            [
                sum(x * y for x, y in zip(v, w, strict=True))
                for w in zip(*B, strict=True)
            ]
            for v in result
        ]
    return result


def transport(G):
    a = (0, 1, 2)
    b = (1, 3, 4)
    A, B, Z = sub(G, a, a), sub(G, b, b), sub(G, a, b)
    T = multiply(inverse(A), Z, inverse(B), sub(G, b, a))
    q = sum(T[i][i] for i in a) - 1
    assert det(Z) == 0 and 0 < q < 1
    assert 1 - q == G[1][1] * det(G) / (det(A) * det(B))
    print("transverse squared singular value", q)
    return q


def audit(name, periods, raw, start, peers):
    words = C["read"](
        name,
        periods,
        start,
        peers,
        raw,
        policy if name != "D2" else C["policy"],
        RATES if name == "D1" else None,
    )
    extra, back = second(peers, raw, start, words[1])
    results = census(words, extra)
    n = sum(results.values())
    law = {k: F(t, n) for k, t in results.items()}
    rates = tuple(F(sum(v), len(v)) for v in (words[0], words[2], back[35], back[37]))
    print(name, rates, len(results), n, Counter(extra))
    exact = lists(rates)
    matched = name != "D2"
    assert set(law) == set(exact) and len(law) == 48
    assert (exact == law) == matched
    assert rates == (
        F(16, 41),
        F(13, 27),
        F(144, 329),
        F(1, 2) if name == "D1" else F(20, 47),
    )
    assert n == {"D1": 7406058, "D2": 3876195, "D47": 47 * 3876195}[name]
    if name == "D47":
        assert len(back[37]) == 15463
        assert back[35] == back[35][:329] * 47
        assert back[37] == back[37][:2209] * 7
        assert {sum(back[37][i:2209:47]) for i in range(47)} == {20}
    assert len(back[35]) == len(back[37]) == sum(words[1])
    for u in (35, 37):
        assert back[u][-1] == 0
    assert {sum(words[2][i::3]) for i in range(3)} == {13}
    G = model(rates)
    paths = {row: path(row) for row in law}
    proj = [
        [sum(p * paths[k][i][j] for k, p in law.items()) for j in range(5)]
        for i in range(5)
    ]
    assert [(i, j) for i in range(5) for j in range(5) if G[i][j] != proj[i][j]] == (
        [] if matched else [(3, 3), (3, 4), (4, 3), (4, 4)]
    )
    assert proj[3][4] - proj[4][3] == (0 if matched else F(2356, 1292065))
    marked = {row: sum(1 << i for i in range(5) if v[i][i]) for row, v in paths.items()}
    counted = {
        mask: sum(p for k, p in law.items() if marked[k] & mask == mask)
        for mask in range(1, 32)
    }
    predicted = {
        sum(1 << i for i in cols): det(sub(G, cols, cols))
        for size in range(1, 6)
        for cols in combinations(range(5), size)
    }
    print(
        "mismatches",
        sum(counted[k] != v for k, v in predicted.items()),
        counted[31],
        predicted[31],
    )
    assert [k for k in counted if counted[k] != predicted[k]] == (
        [] if matched else list(range(8, 32))
    )
    if name != "D1":
        assert predicted[31] == F(3159424, 60727055)
        assert (predicted[31] * 3876195).denominator == 47
    if matched:
        assert transport(G) == (
            F(20150886263, 137819393703)
            if name == "D1"
            else F(123464497183, 775047515967)
        )
    else:
        assert counted[31] == F(66977, 1292065)
    phase = hermitian(counted, G)
    assert phase == (0 if matched else F(6835093522143741175, 309974693522277368816))
    assert tolerance(counted) == {"D1": 5967756, "D2": 5400127, "D47": 5390749}[name]
    return law, G, counted


def check(native=False):
    data = decompress((HERE / "frames.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    ext = decompress((HERE / "extended.gz").read_bytes())
    assert (
        sha256(ext).hexdigest()
        == "bc19d9bfc866b873368885690bd6cb399224ea455060fec4fb2b44925a844d07"
    )
    if native:
        assert data == acquire("D1", N)
        assert ext == acquire("D47", EXTENDED)
    old = decompress((HERE / "calls.gz").read_bytes())
    assert sha256(old).hexdigest() == C["DIGEST"]
    i = C["NAMES"].index("D2")
    both = []
    for (books, peers, first, _), [row], previous, [third] in zip(
        C["SRC"]["captures"](),
        json.loads(data),
        json.loads(old),
        json.loads(ext),
        strict=True,
    ):
        start = {
            u: (first[u] + sum(w.count(j) for j in range(3))) % 3
            for u, w in books.items()
        }
        both.append(
            (
                audit("D1", N, row, start, peers),
                audit("D2", C["PERIODS"][i], previous[i], start, peers),
                audit("D47", EXTENDED, third, start, peers),
            )
        )
    assert len(both) == 2 and both[0] == both[1]
    original, extended = both[0][1:]
    assert original[1] == extended[1]
    assert all(original[2][k] == extended[2][k] for k in range(1, 8))
    return both[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check("--acquire" in sys.argv)
