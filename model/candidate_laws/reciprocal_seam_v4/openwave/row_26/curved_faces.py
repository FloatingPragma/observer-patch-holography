"""Curved tetrahedron Jacobian via central projection onto a vertex tangent plane."""

from math import factorial
from flint import arb, arb_mat, ctx

from . import ruler_area

# Positions in (a,b,c,d) on the four-holder cut.
ID = ((None, 0, 1, 2), (0, None, 3, 1), (1, 3, None, 0), (2, 1, 0, None))


def kernel(x, k):
    """(1-cos sqrt(Kx))/K with its x derivative. Real continuation at and below 0."""
    assert 0 < x < 2 and abs(k * x) < arb(".05")
    tail = arb(0, "1e-16")
    w = -k * x
    a, b = arb(0), arb(0)
    for j in reversed(range(7)):
        a = a * w + arb(1) / factorial(2 * j + 2)
        b = b * w + arb(j + 1) / factorial(2 * j + 2)
    return x * a + tail, b + tail


def simplex(x, k, sites):
    d = len(sites)
    data = [kernel(y, k) for y in x] + [(arb(0), arb(0))]
    edge = [ID[0][i] for i in sites]
    c = [1 - k * data[e][0] for e in edge]
    assert all(y > 0 for y in c)
    w = arb_mat(d, d)
    grad = [arb_mat(d, d) for _ in range(4)]
    for i, left in enumerate(edge):
        for j, right in enumerate(edge):
            o = ID[sites[i]][sites[j]] if i != j else 4
            a, b, e = [data[r][0] for r in (left, right, o)]
            w[i, j] = (a + b - e - k * a * b) / (c[i] * c[j])
            for h in range(4):
                da, db, de = [data[r][1] if h == r else 0 for r in (left, right, o)]
                grad[h][i, j] = (da * c[j] + db * c[i] - de) / (c[i] * c[j]) + k * w[
                    i, j
                ] * (da / c[i] + db / c[j])
    for n in range(1, d + 1):
        assert arb_mat([[w[i, j] for j in range(n)] for i in range(n)]).det() > 0
    z = w.det()
    cof = arb_mat(
        [
            [
                (-1) ** (i + j)
                * arb_mat(
                    [
                        [w[h, col] for col in range(d) if col != j]
                        for h in range(d)
                        if h != i
                    ]
                ).det()
                for j in range(d)
            ]
            for i in range(d)
        ]
    )
    t = 1 + k * arb(0).union(max(w[i, i].upper() for i in range(d)))
    assert t > 0

    # Bounds on the normalized volume and its first variation at any shape
    # in the data box. Lambda^T W lambda is between 0 and max W_ii.
    def mean(g):
        return (sum(g.entries()) + sum(g[i, i] for i in range(d))) / ((d + 1) * (d + 2))

    # First-order integral remainder. The mean-value multipliers apply
    # pointwise to nonnegative q, but q' can have either sign.
    M = 1 - (d + 1) * k * mean(w) * t.sqrt() ** (-(d + 3)) / 2
    row = []
    for g in grad:
        dw = arb(0)
        for u in g.entries():
            dw = dw.union(u)
        dm = -(d + 1) * k * (mean(g) + (t.sqrt() ** (-(d + 3)) - 1) * dw) / 2
        dz = sum(u * v for u, v in zip(cof.entries(), g.entries(), strict=True))
        row.append(4 * (dz * M * M + 2 * z * M * dm))
    return row


def rows(x, k):
    # Face 124 has sides a,b,c. Face 123 has sides a,b,d.
    return [simplex(x, k, sites) for sites in [(1, 2, 3), (1, 3), (1, 2)]] + [
        [1, 0, 0, 2]
    ]


def certificate():
    """Cover curvature intervals of width .0001 without selecting a fitted K."""
    with ctx.workprec(160):
        origin = [arb(y) for y in (".08949497", ".27795169", ".42072747", ".07919498")]
        x = [1 + y for y in origin]
        base = arb_mat(ruler_area.rows(x)).inv()
        eye = arb_mat([[int(i == j) for i in range(4)] for j in range(4)])
        radius = arb(".12")
        d = arb_mat([[base[i, 3] + arb(0, radius)] for i in range(4)])
        shape = [
            y + arb(0, ".00001") + arb(0, ".0002") * s
            for y, s in zip(x, d.entries(), strict=True)
        ]
        for j in range(-100, 100):
            k = arb(2 * j + 1, 1) / 20000
            R = eye - base * arb_mat(rows(shape, k))
            assert all(
                sum(abs(R[i, j]) for j in range(4)) < arb(".2") for i in range(4)
            )
            assert all(abs(x) < radius for x in (R * d).entries())
        delta = d.entries()
        for sign in (-1, 1):
            # Both paired edges appear twice in the preparation budget.
            stock = arb(0)
            for v in delta + delta[:2]:
                y = sign * v
                assert abs(y) > 0
                stock += y * 3 / 2 if y > 0 else -3 * y
            assert stock / 5000 < arb(".0019")
        return origin, delta
