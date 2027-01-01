"""Bound the state radius from measured split frequencies and linear sign relations."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parents[1] / "read.py"))
PAIRS = (0, 1, 2, 4, 7, "T")
SPLITS = (1, 2, 5, 6, 7)
# Eight times the signed split frequencies for u=(z, L-R, M-N).
A = ((1, -1, 1), (1, 1, 1), (1, -1, -1), (1, 1, -1), (4, 0, 0))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def radius_squared(u):
    z, r, t = u
    return z * z + (r * r + t * t) / 3


def sign(bits):
    return (-1) ** bits.bit_count()


def measurements():
    """All 40 instructions on three mounts. Only three local receipts are read."""
    mounts = J["SRC"]["A"]["archive"]()
    assert [lab["root"] for lab in mounts] == [1028, 32674306, 32674306]
    table, turn = {}, {}
    for lab in mounts:
        for v, x, order, s in product(SPLITS, range(8), range(2), range(8)):
            word = bytes.fromhex(lab["records"][f"{v}{x}{order}{s}"][str(lab["root"])])
            marks = [b // 8 for b in word if b % 8 >= 3]
            assert len(marks) == 3 and set(marks) <= {3, 5, 7}
            value = (-1) ** marks.count(7)
            lane = turn if order else table
            assert value == lane.setdefault((v, x, s), value)
    rotation = {}
    for v, x in product(SPLITS, range(8)):
        # Recover the new split from the three single-bit tests after one turn.
        w = sum(s for s in (1, 2, 4) if turn[v, x, s] != turn[v, x, 0])
        assert w in SPLITS and w == rotation.setdefault(v, w)
        for s in range(8):
            assert table[v, x, s] == sign(x) * sign(v & s)
            assert turn[v, x, s] == table[w, x, s]
        z, left, right, d, m, b, c, h = (table[v, x, s] for s in range(8))
        assert z + left + right == z + m + h == -d and b + c == z + d
    assert set(rotation.values()) == set(SPLITS)
    return table, rotation


def prepare(tickets, table):
    """Recover the eight means, split frequencies and signed split frequencies."""
    n = len(tickets)
    counts = Counter(tickets)
    assert all(v in SPLITS and x in range(8) for v, x in counts)
    for v, p in product(SPLITS, (1, -1)):
        assert len({counts[v, x] for x in range(8) if sign(x) == p}) == 1
    frequencies = tuple(F(sum(b == v for b, _ in tickets), n) for v in SPLITS)
    w = tuple(F(sum(sign(x) for b, x in tickets if b == v), n) for v in SPLITS)
    means = tuple(F(sum(table[v, x, s] for v, x in tickets), n) for s in range(8))
    assert w == tuple(sum(sign(s & v) * means[s] for s in range(8)) / 8 for v in SPLITS)
    z, left, right, d, m, b, c, h = means
    u = (z, left - right, m - h)
    linear = z + left + right == z + m + h == d == 0 and b == c == z / 2
    assert linear == (d == 0 and b == c)
    assert linear == (tuple(dot(row, u) / 8 for row in A) == w)
    return frequencies, u, linear


def solve(rows):
    """Return the unique solution of a square system, or None at lower rank."""
    mat = [list(map(F, row)) for row in rows]
    n = len(mat)
    assert all(len(row) == n + 1 for row in mat)
    for i in range(n):
        k = next((j for j in range(i, n) if mat[j][i]), None)
        if k is None:
            return None
        mat[i], mat[k] = mat[k], mat[i]
        mat[i] = [x / mat[i][i] for x in mat[i]]
        for j in range(n):
            if i != j and (a := mat[j][i]):
                mat[j] = [x - a * y for x, y in zip(mat[j], mat[i], strict=True)]
    return tuple(row[-1] for row in mat)


def vertices(frequencies, n):
    """All vertices with n strictly positive mixing weights."""
    hits = set()
    for chosen in combinations(frequencies, n):
        weights = [frequencies[i] for i in chosen]
        for active in combinations(range(len(SPLITS)), n + 2):
            for signs in product((-1, 1), repeat=n + 2):
                eq = [[0, 0, 0] + [1] * n + [1]]
                for j, s in zip(active, signs, strict=True):
                    eq.append(
                        [s * x for x in A[j]] + [-8 * f[j] for f in weights] + [0]
                    )
                v = solve(eq)
                if v is None or min(v[3:]) <= 0:
                    continue
                u = v[:3]
                if all(
                    abs(dot(row, u)) <= 8 * dot(col, v[3:])
                    for row, col in zip(A, zip(*weights, strict=True), strict=True)
                ):
                    hits.add((chosen, v))
    return hits


def audit(vertices_by_support, poles, expected, mixed_max):
    one, two, three = (
        {(keys, v) for keys, v in hits if set(keys) <= poles.keys()}
        for hits in vertices_by_support
    )
    assert (len(one), len(two), len(three)) == expected
    assert max(radius_squared(v[:3]) for _, v in one) == 1
    assert max(radius_squared(v[:3]) for _, v in two) == mixed_max
    assert {(key, v[:3]) for (key,), v in one if radius_squared(v[:3]) == 1} == {
        (key, tuple(s * x for x in u)) for key, u in poles.items() for s in (-1, 1)
    }
    return expected


def check():
    table, rotation = measurements()
    pools = J["pools"]()
    # The early six enrollments are supplied. The four slow preparations
    # use P and F's recorded timing comparisons, with a supplied translation.
    frequencies = {}
    poles = {}
    for key, tickets in pools.items():
        freq, u, linear = prepare(tickets, table)
        assert prepare(J["SRC"]["opposite"](tickets), table) == (
            freq,
            tuple(-x for x in u),
            linear,
        )
        if key in PAIRS:
            assert linear and radius_squared(u) == 1 and min(freq) > 0
            frequencies[key] = freq
            poles[key] = u
        else:
            assert freq == frequencies[1]
            assert linear == (key in ("slow0", "slow1"))
            if linear:
                assert radius_squared(u) == F(2, 3)
    assert set(pools) == set(PAIRS) | {f"slow{i}" for i in range(4)}
    # The five signed frequencies are the unique inverse on the eight settings.
    for i in range(3):
        u = tuple(F(k == i) for k in range(3))
        z, r, t = u
        model = (
            z,
            (r - z) / 2,
            (-r - z) / 2,
            0,
            (t - z) / 2,
            z / 2,
            z / 2,
            (-t - z) / 2,
        )
        for v in range(8):
            want = dot(A[SPLITS.index(v)], u) if v in SPLITS else 0
            assert sum(sign(s & v) * m for s, m in enumerate(model)) == want
    # Close the original six under the measured permutation on fresh tickets.
    # This does not assert repeated physical action on an already read ticket.
    base = poles.copy()
    for key in PAIRS:
        tickets = pools[key]
        z, r, t = poles[key]
        for step in range(1, 5):
            tickets = tuple((rotation[v], x) for v, x in tickets)
            z, r, t = z, -t, r
            f, u, linear = prepare(tickets, table)
            assert linear and u == (z, r, t)
            if key == "T" and step < 4:
                assert f not in frequencies.values() and min(f) > 0
                frequencies[f"T{step}"] = f
                poles[f"T{step}"] = u
            else:
                assert (f, u) in zip(frequencies.values(), poles.values(), strict=True)
        assert Counter(tickets) == Counter(pools[key])
    nodes = [vertices(frequencies, n) for n in (1, 2, 3)]
    old = audit(nodes, base, (52, 6, 0), F(5, 6))
    extended = audit(nodes, poles, (94, 16, 0), F(15, 16))
    # A new use of the same straight writer tickets outside the frequency hull.
    stress = [
        (v, x)
        for v, x in product((1, 2, 5, 6), range(8))
        if sign(x) == (-1 if v in (1, 5) else 1)
    ]
    freq, u, linear = prepare(stress, table)
    assert linear and freq[-1] == 0 and u == (0, 2, 0) and radius_squared(u) == F(4, 3)
    # Both tests matter, holding the unsigned L census fixed.
    for selected, expected in (((), (F(1, 2), 0)), ((1,), (0, -1))):
        tickets = [
            (v, x if (sign(x) > 0) == (v in selected) else x ^ 1) for v, x in pools[1]
        ]
        freq, _, linear = prepare(tickets, table)
        assert freq == frequencies[1] and not linear
        d, b, c = (
            F(sum(table[v, x, s] for v, x in tickets), len(tickets)) for s in (3, 5, 6)
        )
        assert (d, b - c) == expected
    return old, extended


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Vertices by number of active split distributions:", check())
