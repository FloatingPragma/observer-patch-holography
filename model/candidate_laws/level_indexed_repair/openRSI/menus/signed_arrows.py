"""Finite check of all selected menus with two matched and two unmatched per side."""

from collections import Counter
from itertools import product


def anti(left, right):
    """Commutator bit of Pauli strings stored as masks (X, Z)."""
    (x, z), (a, b) = left, right
    return ((x & b) ^ (z & a)).bit_count() % 2


def axis(c):
    first = 1 << (abs(c) - 1)
    return first, first - 1


def check_menu(alice, bob, p, q):
    unmatched = range(2, 4)
    reciprocal = [
        (x, y) for x, y in product(unmatched, repeat=2) if y in alice[x] and x in bob[y]
    ]
    a = sum(p[x - 2] for x, _ in reciprocal)
    b = sum(q[y - 2] for _, y in reciprocal)
    if a > b:
        return check_menu(bob, alice, q, p)

    strong_a = any(alice[x][1] < 2 for x in unmatched)
    strong_b = any(bob[y][1] < 2 for y in unmatched)
    if not reciprocal and not strong_a and strong_b:
        return check_menu(bob, alice, q, p)

    v, w = list(range(1, 5)), list(range(1, 5))
    single = set()
    if reciprocal:
        branch = "reciprocal"
        for x, y in reciprocal:
            v[x] = -v[bob[y][0]]
            single.add(x)
    elif strong_a:
        branch = "two matched"
        w[1] = -w[0]
    else:
        for y in unmatched:
            x = bob[y][1]
            if bob[y][0] != bob[alice[x][1]][0]:
                branch = "two centres"
                v[x] = -v[bob[y][0]]
                break
        else:
            branch = "one centre"
            for y in unmatched:
                v[bob[y][1]] = -v[bob[y][0]]
            single.update(unmatched)

    cells = {}

    def require(x, y, bit):
        key = (abs(v[x]), abs(w[y]))
        assert cells.setdefault(key, bit) == bit

    for x in unmatched:
        for y in alice[x][: 1 if x in single else 2]:
            require(x, y, 0)
    for y in unmatched:
        for x in bob[y]:
            require(x, y, 1)

    J = [(0, sum(cells.get((abs(i), k), 0) << (k - 1) for k in range(1, 5))) for i in v]
    K = [
        (0, sum((1 - cells.get((k, abs(i)), 0)) << (k - 1) for k in range(1, 5)))
        for i in w
    ]
    for x, y in product(range(4), repeat=2):
        a = anti(J[x], axis(w[y]))
        b = anti(K[y], axis(v[x]))
        assert a + b == 1
        if x in unmatched and y in alice[x][: 1 if x in single else 2]:
            assert not a
        if y in unmatched and x in bob[y]:
            assert not b

    scores = Counter()
    for x in unmatched:
        left, right = (w[y] for y in alice[x])
        assert left != right
        if x in single:
            assert abs(left) != abs(right)
            scores[1] += p[x - 2]
        else:
            scores[4 if left == -right else 2] += p[x - 2]
    for y in unmatched:
        left, right = (v[x] for x in bob[y])
        assert left != right
        scores[4 if left == -right else 2] += q[y - 2]
    assert sum(scores.values()) == sum(p) + sum(q)
    assert (scores[1] + 2 * scores[4]) ** 2 > 2 * (scores[1] + scores[4]) ** 2
    return branch


def check():
    # All selected choices whether or not the mutual equal-weight graph
    # would actually leave these settings unmatched.
    choices = [(0, 1), *product(range(2), (2, 3))]
    branches = Counter()
    for a, b, c, d in product(choices, repeat=4):
        for x, y in product((1, 2, 3), repeat=2):
            name = check_menu(((), (), a, b), ((), (), c, d), (x, 4 - x), (y, 4 - y))
            branches[name] += 1
    assert len(branches) == 4 and sum(branches.values()) == 5625
    print(dict(branches))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    check()
