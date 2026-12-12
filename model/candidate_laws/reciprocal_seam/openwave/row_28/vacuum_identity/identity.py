"""Compute the shell identity directly from a round metric and its Ricci tensor."""

import sympy as sp


def derive():
    t, r, theta, phi = coords = sp.symbols("t r theta phi", positive=True)
    q = sp.Function("q", positive=True)(r)
    u = sp.Function("u", positive=True)(r)
    metric = sp.diag(-(q**2), 1 / u**2, r**2, r**2 * sp.sin(theta) ** 2)
    inverse = metric.inv()

    def diff(x, i):
        return sp.diff(x, coords[i])

    ids = range(4)
    conn = {
        (a, b, c): sum(
            inverse[a, d]
            * (diff(metric[d, b], c) + diff(metric[c, d], b) - diff(metric[b, c], d))
            / 2
            for d in ids
        )
        for a in ids
        for b in ids
        for c in ids
    }

    def ricci(i):
        return sp.simplify(
            sum(
                diff(conn[k, i, i], k)
                - diff(conn[k, k, i], i)
                + sum(
                    conn[k, k, j] * conn[j, i, i] - conn[k, i, j] * conn[j, k, i]
                    for j in ids
                )
                for k in ids
            )
        )

    time = ricci(0) / q**2
    radial = sp.simplify(time + ricci(1) * u**2)
    angular = sp.simplify(time + ricci(2) / r**2)
    assert sp.simplify(time + ricci(3) * inverse[3, 3] - angular) == 0
    y = u / q
    acceleration = u * sp.diff(q, r) / q
    gap = 1 - u**2 + r * u * acceleration
    assert sp.simplify(radial + 2 * u * q * sp.diff(y, r) / r) == 0
    assert (
        sp.simplify(
            sp.diff(r * gap / y, r) - r**2 / y * (angular + radial / (2 * u**2))
        )
        == 0
    )
    Y = sp.symbols("Y", positive=True)
    corrected = (q**2 - 1 / Y**2) / r**2
    gain = 2 / (r**4 * y)
    extra = 2 / r**3 * (1 / Y**2 - 1 / y**2)
    assert sp.simplify(sp.diff(corrected, r) - (gain * r * gap / y + extra)) == 0
    f = sp.Function("f", positive=True)(r)
    regular = {u: sp.sqrt(f), q: sp.sqrt(f)}
    assert (
        sp.simplify(gap.subs(regular).doit() - r**3 * sp.diff((f - 1) / r**2, r) / 2)
        == 0
    )

    def trial(f, w):
        return [
            sp.factor(x.subs({q: sp.sqrt(w), u: sp.sqrt(f)}).doit())
            for x in (gap, radial, angular)
        ]

    k, c = sp.symbols("k c", positive=True)
    f = 1 - k * r**2
    assert trial(f, f) == [0, 0, 0]
    alt = f + c * r**4
    assert trial(alt, alt) == [c * r**4, 0, 5 * c * r**2]
    assert trial(1, sp.exp(2 * c * r**2)) == [
        2 * c * r**2,
        4 * c,
        4 * c * (c * r**2 + 1),
    ]
    # A regular change invisible at r=1 to value and first derivative.
    foil = f + c * r**4 * (1 - r**2) ** 2
    g, x, b = trial(foil, foil)
    assert g.subs(r, 1) == 0 and x == 0
    assert b.subs(r, sp.Rational(1, 4)) > 0 and b.subs(r, sp.Rational(3, 4)) < 0
    print(
        "Ricci identity, radial condition, interior equation and four controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    derive()
