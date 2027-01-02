"""Two incoming contacts at 10 and a five-velocity test of a coherent source."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


def contacts():
    reader = run_path(str(Path(__file__).with_name("kicks.py")))
    t, c, u, ids = (reader[k] for k in ("T", "C", "U", "IDS"))
    assert ids[5] == 10
    orders = Counter()
    for row in t["records"]() + c["records"]() + u["records"](t):
        pr, s, a, b = row[:4]
        raw = tuple(map(bytes.fromhex, row[7]))
        links = c["G"]["ROUTES"](pr, raw)[5]
        j = 125 + 6 * s - (a ^ b)
        hits = [(i, ids[v]) for i, v, k in links if j <= i <= j + 1]
        order = (23, 3) if pr else (3, 23)
        assert hits == [(j, order[0]), (j + 1, order[1])]
        assert not any(v == 10 and j <= k <= j + 2 for v, k, _ in row[6])
        orders[order] += 1
    assert orders == {(23, 3): 352, (3, 23): 352}
    return orders


# The basis (U,x,sqrt(3)y,Z) gives rational coordinates even for the trine.
AXES = ((0, 0, 4), (0, 0, -4), (4, 0, 0), (-2, 2, 0), (-2, -2, 0))
V = tuple(tuple(Q(i, 3) for i in (5, *v)) for v in AXES)


def contrasts(q):
    a, b, c, d, e = q
    return Q(9, 16) * ((a + b) / 2 - (c + d + e) / 3), Q(9, 80) * (a - b)


def frame_check():
    for u, x, y, z in V:
        assert -u * u + x * x + 3 * y * y + z * z == -1 and u > 0
    # All ten independent entries of an arbitrary symmetric tensor.
    for i, j in combinations_with_replacement(range(4), 2):
        obs = [v[i] * v[j] * (1 if i == j else 2) for v in V]
        target = {(1, 1): -Q(1, 2), (2, 2): -Q(1, 6), (3, 3): Q(1)}.get((i, j), 0)
        assert contrasts(obs) == (target, int((i, j) == (0, 3)))
    for sign in (-1, 1):
        weights = []
        for i in range(5):
            x, y = contrasts([Q(i == j) for j in range(5)])
            weights.append(x + sign * y)
        assert sorted(w * 160 for w in weights) == [-30, -30, -30, 27, 63]
        assert sum(weights) == 0 and sum(map(abs, weights)) == Q(9, 8)
        # Each branch saturates on the same error pattern.
        x, y = contrasts(list(map(Q, (1, 1, -1, -1, -1))))
        assert x + sign * y == Q(9, 8)


def transverse(q):
    a, b, c = q[2:]
    return (2 * a - b - c) * Q(3, 16), (c - b) * Q(9, 16)  # D, sqrt(3) C


def corrected(q):
    # Two opposite transverse boosts determine the third odd term by closure.
    p = (q[2] - q[5]) / 2
    r = (q[3] - q[6]) / 2
    return transverse((q[0], q[1], q[2] - p, q[3] - r, q[4] + p + r))


def transfer_check():
    # Three unconstrained common or transverse errors can be invisible to X,Y.
    assert contrasts(list(map(Q, (7, 7, 12, 3, 6)))) == (0, 0)
    # The other two contrasts recover the transverse spin-two part when
    # mixed time-transverse terms vanish. A transverse flux alone aliases it.
    for i, j in combinations_with_replacement(range(4), 2):
        obs = [v[i] * v[j] * (1 if i == j else 2) for v in V]
        d, c = transverse(obs)
        if i == 0 and j in (1, 2):
            assert d or c
        else:
            assert d == {(1, 1): Q(1, 2), (2, 2): -Q(1, 6)}.get((i, j), 0)
            assert c == int((i, j) == (1, 2))
        rev = [(u, -x, -y, z) for u, x, y, z in V[2:4]]
        full = obs + [v[i] * v[j] * (1 if i == j else 2) for v in rev]
        assert corrected(full) == (
            {(1, 1): Q(1, 2), (2, 2): -Q(1, 6)}.get((i, j), 0),
            int((i, j) == (1, 2)),
        )
    # Maximum norm of the error on the two transverse contrasts occurs
    # at a vertex of the cube, by convexity.
    radius = []
    for e in product((-1, 1), repeat=3):
        d, c = transverse((0, 0, *e))
        radius.append(d * d + c * c / 3)
    assert max(radius) == Q(9, 16)
    radius = []
    for e in product((-1, 1), repeat=5):
        d, c = corrected((0, 0, *map(Q, e)))
        radius.append(d * d + c * c / 3)
    assert max(radius) == Q(81, 64)


def field_check():
    # Two waves along +Z and -Z. The components are in an orthonormal basis.
    # A quadratic identity in each pair of components is determined by
    # its values on the basis vectors and all their pairwise sums.
    for i, j in combinations_with_replacement(range(4), 2):
        a, b, c, d = (Q(k in (i, j)) for k in range(4))
        ex, ey = a + c, b + d
        bx, by = d - b, a - c
        density = (ex**2 + ey**2 + bx**2 + by**2) / 2
        xx = density - ex**2 - bx**2
        yy = density - ey**2 - by**2
        xy = -ex * ey - bx * by
        zz = density
        tz = ey * bx - ex * by
        left, right = a * a + b * b, c * c + d * d
        assert xx + yy == 0 and zz == left + right and tz == right - left
        assert (xx, xy) == (2 * (b * d - a * c), -2 * (a * d + b * c))
        assert xx**2 + xy**2 == 4 * left * right == zz**2 - tz**2
        assert ((ex + by) ** 2 + (ey - bx) ** 2) / 4 == left
        assert ((ex - by) ** 2 + (ey + bx) ** 2) / 4 == right
        assert zz - abs(tz) == 2 * min(left, right)
        if (i, j) == (0, 2):
            assert density + xx == 0 and zz - abs(tz) == 2
    # A single ray, either sign. The boundary occurs at axial incidence.
    for n in range(-48, 49):
        z = Q(n, 48)
        x = (3 * z * z - 1) / 2
        assert x - abs(z) == (3 * abs(z) + 1) * (abs(z) - 1) / 2 <= 0
    # An unresolved change of direction can give the very same positive gap.
    for f in (Q(1, 4), Q(1, 2), Q(3, 4)):
        assert 1 - abs(f - (1 - f)) == 2 * min(f, 1 - f) > 0


def check():
    frame_check()
    transfer_check()
    field_check()
    return contacts()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Orders at 10", dict(check()))
