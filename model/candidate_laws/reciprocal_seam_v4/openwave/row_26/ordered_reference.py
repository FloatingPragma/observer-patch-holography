"""Certify positive preparations of two overlapping ordered triple references."""

from functools import lru_cache
from itertools import permutations

from flint import acb, acb_mat, arb, ctx

# Isolating interval centres in units of 1e-5 for Re(F)+2 Im(F).
# F is the two-visit operator B then A after dropping common phases.
MODES = (
    ((0, 0, 0, 0, 0, 1), (100000, -146825)),
    ((0, 0, 0, 0, 1, 2), (223602, -17431, -127596)),
)


def dag(a):
    return a.conjugate().transpose()


def signs(stock):
    words = sorted(set(permutations(stock)))
    eye = acb_mat([[int(a == b) for a in words] for b in words])

    def odd(i, j):
        def swap(x):
            row = list(x)
            row[i], row[j] = row[j], row[i]
            return tuple(row)

        return (eye - acb_mat([[int(a == swap(b)) for a in words] for b in words])) / 2

    return eye, odd, words


def support(stock):
    eye, odd, _ = signs(stock)
    p = [odd(i, i + 1) for i in range(5)]
    t = [eye - acb(1, 1) * x for x in p]
    a, b = t[1] * t[3], t[0] * t[2] * t[4]
    f = a * b
    h = (f + dag(f)) / 2 - acb(0, 1) * (f - dag(f))
    c = p[1] + p[2] + odd(1, 3)
    chi = p[2] + 2 * dag(t[2]) * p[1] * t[2] - c
    alt = c * (2 * c - 3 * eye) / 9
    return eye, h, [p[1], p[2], odd(1, 3), chi, alt, eye, p[0], odd(0, 2), odd(0, 3)]


def isolate(poly, centre, *, rounds=165):
    """Opposite signs plus nonzero derivative enclose a simple real root."""
    if centre == 100000:
        assert poly(1).is_zero() and abs(poly.derivative()(1)) > 0
        return arb(1)
    a, b = (arb(centre + i) / 100000 for i in (-1, 1))
    lo, hi = (poly(x).real for x in (a, b))
    assert lo * hi < 0
    for _ in range(rounds):
        z = (a + b) / 2
        m = poly(z).real
        assert abs(m) > 0
        if m * lo > 0:
            a = z
        else:
            b = z
    root = a.union(b)
    assert abs(poly.derivative()(root).real) > 0
    return root


def columns(stock, centres):
    return traces(*support(stock), centres)


def traces(eye, h, obs, centres, *, rounds=165):
    poly = h.charpoly()
    for centre in centres:
        root = isolate(poly, centre, rounds=rounds)
        # Horner on the divided difference (p(H)-p(root)I)/(H-root I).
        q = eye
        v = acb(1)
        for i in reversed(range(1, poly.degree())):
            v = root * v + poly[i]
            q = h * q + v * eye
        proj = q / poly.derivative()(root)
        assert abs(proj.trace() - 1) < arb("1e-21")
        yield [(proj * x).trace().real for x in obs]


@lru_cache(maxsize=1)
def certificate():
    """Weights are the solution of the exact system, not rounded copies."""
    with ctx.workprec(384):
        modes = [col for stock, centres in MODES for col in columns(stock, centres)]
        modes.append(
            [arb(1) / 3] * 3 + [arb(0), arb(1) / 27, arb(1)] + [arb(1) / 3] * 3
        )
        m = acb_mat([x[:6] for x in modes]).transpose()
        assert abs(m.det()) > 0
        beta = 2 * arb(2).log() / 3
        f = arb(3).sqrt() / 2
        e = [(-beta * t).exp() for t in (0, arb(3) / 2 - f, arb(3) / 2 + f, 3)]
        norm = 10 * e[0] + 8 * (e[1] + e[2]) + e[3]
        p = (4 * (e[1] + e[2]) + e[3]) / norm
        chi = 8 * f * (e[2] - e[1]) / norm
        rhs = acb_mat([[v] for v in [p, p, p, chi, e[3] / norm, 1]])
        sol = m.solve(rhs)
        weights = []
        for i in range(6):
            x = sol[i, 0]
            assert x.imag.contains(0) and x.real > arb("0.034")
            assert x.real.rad() < arb("1e-18")
            weights.append(float(x.real))
        # Held pair signs give nonzero calibration signals on all links.
        pair = acb_mat([x[6:] for x in modes]).transpose() * sol
        wall, far, across = (pair[j, 0].real for j in range(3))
        assert abs(wall - p - chi) < arb("1e-18")
        assert abs(far - arb(".183358873")) < arb("1e-9")
        assert abs(across - arb(".365701510")) < arb("1e-9")
        for x in (wall - far, 2 * p - far - across, far - across):
            assert abs(x) > arb(".0649")
        return tuple(weights)


if __name__ == "__main__":
    print(certificate())
