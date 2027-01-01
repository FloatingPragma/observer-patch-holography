"""Exact coverage and two-reading bounds on the three-sign junction."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("prepare.py")))
A, V, J, dot = (P[k] for k in ("A", "V", "J", "dot"))
AXES = (0, 1, 2, 4, 7, "T")


def image(g):
    return tuple(dot(col, g) for col in zip(*A, strict=True))


def vertices():
    def length(r):
        return r[0]**2 + 3 * (r[1]**2 + r[2]**2)

    corners = {g: image(g) for g in product((-1, 1), repeat=5)}
    assert Counter(map(length, corners.values())) == {0: 2, 16: 4, 28: 8, 60: 8, 64: 10}
    kept = {g: r for g, r in corners.items() if length(r) >= 60}
    for z, x, y in corners.values():
        if length((z, x, y)) == 28:
            for t in (-4, 4):
                assert (t, 2*x, 0) in kept.values() and (t, 0, 2*y) in kept.values()
            assert abs(z) <= 4
    for g, (z, x, y) in kept.items():
        for i, (_, b, c) in enumerate(A[:-1]):
            assert 12*g[i] <= 6 + z + 3*b*x + 3*c*y
        assert 6*g[-1] <= 2 + z
    group = [g for g, r in kept.items() if length(r) == 60 and r[1]*r[2]*r[0] > 0]
    assert len(group) == 4
    assert tuple(map(sum, zip(*map(image, group)))) == (0, 0, 0)
    assert max(abs(sum(col)) for col in zip(*group)) == 2
    distances = Counter()
    for a, b in combinations(A, 2):
        u = tuple(a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3))
        h = sum(abs(dot(row, u)) for row in A)
        assert h == max(dot(r, u) for r in kept.values())
        distances[F(3*h*h, 64*(2*u[0]**2 + dot(u, u)))] += 1
    assert distances == {F(3, 4): 4, F(3, 8): 6}
    return kept


def combine(a, b):
    """Two triples of signs from the private readers. Return the trine weights."""
    na, nb = a.count(1), b.count(1)
    assert na in (1, 2) and nb in (1, 2)
    choose = F(1, 2) + F(na - nb, 3)
    return tuple(choose*(x == 1)/na + (1-choose)*(y == 1)/nb
                 for x, y in zip(a, b, strict=True))


def trine(lab, pools):
    pair, buyer = P["read"](lab)
    counts, pay = [], {}
    for v, x in product(V, range(8)):
        w, y = pair[v, x]
        seen = tuple((-1)**(y.bit_count() + (s & w).bit_count()) for s in (0, 1, 2))
        assert seen == tuple(buyer[v, x, s] for s in (0, 1, 2))
        pay[v, x] = seen
    rules = {(a, b): combine(a, b) for a, b in product(set(pay.values()), repeat=2)}
    assert len(rules) == 36
    for key in AXES + ("slow0", "slow1"):
        for pool in (pools[key], J["SRC"]["opposite"](pools[key])):
            f = Counter(pay[t] for t in pool)
            assert sum(n for a, n in f.items() if a.count(1) == 2) == len(pool)//2
            target = tuple(F(sum((1 + a[j])*n for a, n in f.items()), 3*len(pool))
                           for j in range(3))
            assert sum(target) == 1
            # Acceptance frequencies with one random public question or private trial.
            first = tuple(F(sum(buyer[v, x, j] == 1 for v, x in pool), 3*len(pool))
                          for j in range(3))
            serial = tuple(F(sum(n*(a[j] == 1) for a, n in f.items()), 2*len(pool))
                           for j in range(3))
            assert tuple(2*x for x in first) == target
            assert tuple(4*x/3 for x in serial) == target
            counts.append((f, target))
    # Verify every cross term of the two-draw polynomial on these mixtures.
    for (f, left), (h, right) in product(counts, repeat=2):
        for j in range(3):
            value = sum(n*m*rules[a, b][j] for a, n in f.items() for b, m in h.items())
            assert value / (f.total()*h.total()) == (left[j] + right[j])/2
    for j in range(3):
        f, target = counts[2*j]
        reused = sum(n*rules[a, a][j] for a, n in f.items()) / f.total()
        assert target[j] == F(2, 3) and reused == F(3, 4)
    return counts[0][1]


def calibration(pools):
    B = run_path(str(P["QUARTER"] / "joint_answers/balance/body.py"))
    assert len(B["identity"](pools)) == 6
    assert P["radius"](B["STATES"]["T"]) == 1

    def mean(pool):
        return Counter({t: F(n, len(pool)) for t, n in Counter(pool).items()})

    def blend(key):
        positive = mean(pools[key])
        negative = mean(J["SRC"]["opposite"](pools[key]))
        return Counter({t: (positive[t] + 2*negative[t])/3 for t in positive.keys() | negative.keys()})

    b = blend(4)
    b.update(mean(pools[0]))
    b.subtract(blend(7))
    assert min(b.values()) == 0 and b.total() == 1
    for v, x in product(V, range(8)):
        assert b[v, x] == (F({5: 1, 6: 1, 7: 2}.get(v, 0), 16)
                            if x.bit_count() % 2 == 0 else 0)
    z, m = (sum(n*(-1)**(x.bit_count() + (v & s).bit_count())
                for (v, x), n in b.items()) for s in (0, 4))
    assert (z, m) == (1, -1) and F(8 + 5*z - 4*m, 16) == F(17, 16)


def check():
    kept = vertices()
    pools = J["pools"]()
    calibration(pools)
    labs = J["SRC"]["A"]["archive"]()
    assert len(labs) == 3
    for lab in labs:
        assert trine(lab, pools) == (F(2, 3), F(1, 6), F(1, 6))
    print(f"{len(kept)} directions, universal visibility squared 3/8, "
          "3 mounts x 256 ordered pool pairs. Reuse changes 2/3 to 3/4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
