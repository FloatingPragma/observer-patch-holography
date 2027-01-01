"""An exact finite state and effect calculation using the measured products."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parent / "read.py"))
B = run_path(str(HERE.parents[1] / "completed/public_record.py"))
V = (1, 2, 5, 6, 7)
POLES = (0, 1, 2, 4, 7, "T")
# Signed mean directions (z, sqrt(3)*x, sqrt(3)*y) in rational coordinates.
STATES = {
    0: (1, 0, 0),
    1: (F(-1, 2), F(3, 2), 0),
    2: (F(-1, 2), F(-3, 2), 0),
    4: (F(-1, 2), 0, F(3, 2)),
    7: (F(-1, 2), 0, F(-3, 2)),
    "T": (F(1, 4), F(3, 4), F(3, 2)),
    "slow0": (F(-1, 2), F(1, 2), -1),
    "slow1": (F(-1, 2), F(1, 2), 1),
}
# Eight times the effect vector in units 1, sqrt(3), sqrt(3).
G = ((1, -1, 1), (1, 1, 1), (1, -1, -1), (1, 1, -1), (4, 0, 0))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def sign(x):
    return (-1) ** x.bit_count()


def image(g):
    return tuple(dot(column, g) for column in zip(*G, strict=True))


def norm64(r):
    z, x, y = r
    return z * z + 3 * x * x + 3 * y * y


def identity(pools):
    rows = []
    for key in STATES:
        pool = pools[key]
        census = Counter(pool)
        assert set(v for v, _ in pool) <= set(V)
        for v in V:
            for parity in (1, -1):
                assert len({census[v, x] for x in range(8) if sign(x) == parity}) == 1
        if key in POLES:
            rows.append([F(sum(v == a for v, _ in pool), len(pool)) for a in V])
        for v, col in zip(V, G, strict=True):
            weight = F(sum(sign(x) for a, x in pool if a == v), len(pool))
            assert weight == F(dot(STATES[key], col), 8)
    assert B["rank"](rows) == 5
    assert B["rank"](rows[:5]) == 4
    return rows


def geometry(old, new):
    corners = [image(g) for g in product((-1, 1), repeat=5)]
    assert Counter(map(norm64, corners)) == {0: 2, 16: 4, 28: 8, 60: 8, 64: 10}

    def signed(vertices):
        return {tuple(k * x for x in r) for k in (-1, 1) for r in vertices}

    sharp = signed(old.values())
    added = signed(new.values())
    assert {r for r in corners if norm64(r) == 64} == {
        r for r in sharp if norm64(r) == 64
    }
    assert {r for r in corners if norm64(r) == 60} == {
        r for r in added if norm64(r) == 60
    }
    assert len({r for r in sharp | added if norm64(r) >= 60}) == 18
    for r in corners:
        if norm64(r) in (0, 16):
            assert r[1:] == (0, 0)
        if norm64(r) == 28:
            # Mix the midpoints of two sharp poles at z=4 and two at z=-4.
            assert abs(r[0]) == 2 and abs(r[1]) == abs(r[2]) == 2
            for z in (-4, 4):
                assert (z, 2 * r[1], 0) in sharp and (z, 0, 2 * r[2]) in sharp
    assert new["010"] == (6, 2, 2)
    assert max(abs(sum(r)) for r in sharp) == 8
    assert sum(new["010"]) == 10
    # Q*=(5Z-4M)/8, coordinates (7,0,-2) in these units.
    q = (7, 0, -2)
    assert norm64(q) == 61
    positives = {k: F(1, 2) + F(dot(q, state), 16) for k, state in STATES.items()}
    assert positives[0] == F(30, 32) and positives[4] == F(3, 32)
    assert positives["T"] == F(27, 64)
    assert all(
        (p * (64 if k == "T" else 32)).denominator == 1 for k, p in positives.items()
    )
    assert 28**2 > 32**2 * F(3, 4) > 27**2
    return Counter(map(norm64, corners))


def limits(pools):
    assert (Counter(pools[0]) & Counter(pools[4])).total() == 8
    opp = J["SRC"]["opposite"]
    assert (Counter(pools["T"]) & Counter(opp(pools["T"]))).total() == 8
    # Independent draws of the same pole, revealing only majority.
    means = [1, F(-1, 2), F(-1, 2)]
    assert sum((3 * t - t**3) / 2 for t in map(F, means)) == F(-3, 8)


def clock(products, pools):
    # The half-step test uses eight frequencies of the earlier turned gate.
    def plus(i, j):
        return F(sum(products[v, x, 1][j] == 1 for v, x in pools[i]), len(pools[i]))

    def comparison(i, j, k, last):
        return (plus(i, k) - plus(j, k) - plus(i, last) + plus(j, last)) / 2

    first = comparison(1, 2, 4, 7)
    second = comparison(7, 4, 1, 2)
    assert first == second == F(3, 4)
    assert (first + second - F(3, 4)) / 4 == F(3, 16)
    # Two independent equal choices of no turn or a quarter turn.
    for i, j in product((1, 2, 4, 7), repeat=2):
        v, x, y = STATES[i]
        z, u, w = STATES[j]
        evolved = v * z + F(x * w - y * u, 3)
        assert plus(i, j) == (1 + evolved) / 2
        twice = v * z + F(x * w - y * u, 6)
        gap = abs(plus(i, j) - (1 + twice) / 2)
        assert gap == (F(3, 16) if (i in (1, 2)) != (j in (1, 2)) else 0)
