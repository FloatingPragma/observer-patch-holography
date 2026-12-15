"""Independent control of volume, both face areas and the two equal scores."""

from flint import arb, arb_mat, ctx


def invariants(x):
    # Equal opposite pairs 12/34 and 13/24. Single edges 14 and 23.
    a, b, c, d = x
    h = 2 * a + 2 * b - c - d
    g = c * d - (b - a) ** 2
    return [
        h * g,
        4 * a * b - (a + b - c) ** 2,
        4 * a * b - (a + b - d) ** 2,
        a + 2 * d,
    ]


def rows(x):
    a, b, c, d = x
    h = 2 * a + 2 * b - c - d
    g = c * d - (b - a) ** 2
    return [
        [2 * g + 2 * (b - a) * h, 2 * g - 2 * (b - a) * h, d * h - g, c * h - g],
        [2 * (b + c - a), 2 * (a + c - b), 2 * (a + b - c), 0],
        [2 * (b + d - a), 2 * (a + d - b), 0, 2 * (a + b - d)],
        [1, 0, 0, 2],
    ]


def certify(p):
    """det J is h times a quadratic along every offset. See symbolic test."""
    with ctx.workprec(160):

        def quotient(z):
            x = [q + z for q in p[:4]]
            a, b, c, d = x
            return arb_mat(rows(x)).det() / (2 * a + 2 * b - c - d)

        q, plus, minus = (quotient(s) for s in (0, 1, -1))
        r = (plus - minus) / 2
        t = (plus + minus) / 2 - q
        disc = r * r - 4 * q * t
        assert t < -2 and disc < arb("-.32")
        return q, r, t, disc


def matched(p, u):
    """Change only the two equal scores, with the survey interval included."""
    x = [v + 1 for v in p[:4]]
    base = [v.mid() for v in x]
    target = arb_mat([[0], [0], [0], [u]])

    def plus(y, d, t=1):
        return [a + t * b for a, b in zip(y, d.entries(), strict=True)]

    def step(base, d):
        # Integrate the Jacobian exactly (degree <=2) along the segment.
        def at(t):
            return arb_mat(rows(plus(base, d, t)))

        return ((at(0) + 4 * at(0.5) + at(1)) * d) / 6 - target

    change = arb_mat(4, 1)
    for _ in range(5):
        J = arb_mat(rows(plus(base, change)))
        y = change - J.solve(step(base, change))
        change = arb_mat([[s.mid()] for s in y.entries()])
    P = arb_mat(rows(plus(base, change))).inv()
    ident = arb_mat([[int(i == j) for i in range(4)] for j in range(4)])
    radius = arb("2e-10")
    box = arb_mat([[(-radius).union(radius)] for _ in range(4)])
    jac = arb_mat(rows(plus(x, change + box)))
    rem = ident - P * jac
    assert all(sum(abs(rem[i, j]) for j in range(4)) < arb(".001") for i in range(4))
    # For every compatible reference the Newton map with fixed inverse
    # is a contraction of this box into its interior.
    bound = -P * step(x, change) + rem * box
    assert all(abs(e) < radius for e in bound.entries())
    a, b, c, d = (change + box).entries()
    return [a, b, c, d, b, a]


if __name__ == "__main__":
    from .mixed_area import reference

    print(certify(reference()))
