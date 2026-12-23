"""Algebra and independent numerical checks for the proposed response.
No draws, new releases, or fits to packet data.
"""

from fractions import Fraction as F
from itertools import product
from collections import Counter
import json
import math
import sympy as sp


from .readings import measured, mean


def changed(book, h, j):
    """Read two sign reports on a given side in a common local orientation."""
    replies = []
    for (a, b), ((port, sign),) in book:
        if port == 9:
            break
        if port == 11 and {a, b} == {h, j}:
            replies.append(sign if a == h else -sign)
    x, y = replies
    return int(x != y)


def comparisons():
    out = {}
    for key, books, data in measured():
        counts = []
        for h, (neighbors, _, rx, tx, _) in enumerate(data):
            count = (24 * mean(rx[2]) - 27 * mean(rx[4])) / 13
            assert count == mean(rx[0])
            counts.append(int(count))
            # Recover this count independently on each of the three incoming lanes.
            for k in range(3):
                z = [r[k] for r in rx]
                assert 27 * (count + z[8]) == 24 * (z[2] + z[6]) - 26 * z[4]
                assert (z[6] * 3**6 - count) % 2 == 0
        assert all(sum(x*x for row in data for x in row[2][t]) == 756 for t in range(9))
        rows = []
        for i in range(5):
            left, j, right = (i-1)%5, (i+1)%5, (i+2)%5
            a, b, c = changed(books[left], left, i), changed(books[i], i, j), changed(books[right], right, j)
            assert [counts[i], counts[j]] == [3+a+b, 3+b+c]
            for h, k in ((i, j), (j, i)):
                nbr, _, rx, tx, _ = data[h]
                lane = nbr.index(k)
                x, y = rx[1][lane], tx[1][lane]
                assert (x+y)**2 == (a-c)**2
            rows.append([i, j, counts[i], counts[j], int(a == c)])
        out[key] = rows
    assert out["321/signed"][-1] == [4, 0, 3, 3, 1]
    assert out["881/signed"][-1] == [4, 0, 5, 4, 0]
    return out


def slopes():
    """Enumerate the fair five-edge cycle. No hypothetical packet runs."""
    atoms = list(product((0, 1), repeat=5))
    counts = [(3+a+b, 3+b+c, 3+c+d, 3+d+e, 3+e+a) for a,b,c,d,e in atoms]

    def cost(indices):
        observations = [tuple(row[i] for i in indices) for row in counts]
        freq = Counter(observations)
        assert all(n == 1 << (n.bit_length()-1) for n in freq.values())
        return [6 - freq[row].bit_length() for row in observations]

    x, y, pair, other = map(cost, [(0,), (1,), (0,1), (2,3,4)])
    S = [h-F(i+j, 2) for i,j,h in zip(x, y, pair, strict=True)]
    C = [F((r[0]-r[1])**2, 2) for r in counts]
    D = [F((r[0]+r[1])**2, 2) for r in counts]
    assert all(s-c == 1 for s,c in zip(S, C, strict=True))

    def derivative(values, j):
        return sum(F((-1)**(w[0]+w[j]), 8)*v for w,v in zip(atoms, values, strict=True))

    remote = [derivative(z, 2) for z in (S, C, D, pair, other)]
    adjacent = [derivative(z, 1) for z in (S, C, D, pair, other)]
    assert remote == [-1, -1, 1, -1, F(1,2)]
    assert adjacent[:4] == [0, 0, 2, 1]
    return [list(map(str, row)) for row in (remote, adjacent)]


def symbolic():
    a, b, c, q, chi, u = sp.symbols("a b c q chi u", positive=True)
    p = sp.Matrix([a, b, c, 1 - a - b - c])
    fisher = (
        q
        * p.jacobian([a, b, c]).T
        * sp.diag(*(1 / r for r in p))
        * p.jacobian([a, b, c])
    )
    assert sp.cancel(fisher.det() - q**3 / sp.prod(p)) == 0
    # Unit L. pi is exact. Derive at fixed volume by implicit differentiation.
    s, t = sp.sin(chi), sp.cos(chi)
    volume = 2 * sp.pi * q ** sp.Rational(3, 2) * (chi - s * t)
    area = 4 * sp.pi * q * s * s
    area_slope = sp.diff(area, q) - sp.diff(area, chi) * sp.diff(volume, q) / sp.diff(
        volume, chi
    )
    phi = s * s - sp.Rational(3, 2) * t / s * (chi - s * t)
    assert sp.trigsimp(sp.simplify(area_slope - 4 * sp.pi * phi)) == 0
    integrand = (sp.cos(u) - t) * sp.sin(u) ** 2 / s
    primitive = (sp.sin(u) ** 3 / 3 - t * (u - sp.sin(u) * sp.cos(u)) / 2) / s
    assert sp.trigsimp(sp.diff(primitive, u) - integrand) == 0
    integral = 4 * sp.pi * q**2 * (primitive.subs(u, chi) - primitive.subs(u, 0))
    assert sp.simplify(integral - 4 * sp.pi * q**2 * phi / 3) == 0
    cost = (1 - q) / (2 * q)
    assert (
        sp.simplify(
            2 * sp.pi * integral * (3 / sp.pi) * sp.diff(cost, q) + 4 * sp.pi * phi
        )
        == 0
    )
    assert sp.limit(phi / chi**4, chi, 0) == sp.Rational(1, 5)
    return "Fisher determinant, fixed-volume derivative, primitive, integral, conditional cancellation, small-radius coefficient"


def checks(q, chi):
    # L=eta=1. Numerical Simpson rule with no use of the area formula.
    R = math.sqrt(q)

    def w(r):
        return R * (math.cos(r / R) - math.cos(chi)) / math.sin(chi)

    def f(r):
        return w(r) * 4 * math.pi * R**2 * math.sin(r / R) ** 2

    n = 2048
    step = R * chi / n
    integral = (
        math.fsum((4 if i % 2 else 2) * f(i * step) for i in range(1, n)) * step / 3
    )

    # Use a separate volume solver for the geometric slope.
    def volume(r, x):
        return 2 * math.pi * r**3 * (x - math.sin(x) * math.cos(x))

    v = volume(R, chi)

    def surface(z):
        lo, hi = 0, math.pi / 6
        r = math.sqrt(z)
        for _ in range(70):
            mid = (lo + hi) / 2
            if volume(r, mid) < v:
                lo = mid
            else:
                hi = mid
        return 4 * math.pi * z * math.sin(mid) ** 2

    h = q * 1e-4
    da = (surface(q + h) - surface(q - h)) / (2 * h)
    loss = 3 * integral / q**2
    assert abs(da / loss - 1) < 2e-6
    return dict(
        q=q,
        angle=chi,
        area_slope=da,
        integrated_weight=integral,
        predicted_magnitude=loss,
        ratio=da / loss,
        raw_pair_ratio_at_gain_fixed_on_q_half=4 * q * q,
    )


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(comparisons()))
    print(slopes())
    print(symbolic())
    for q in (0.5, 0.25, 0.125):
        for n in (16, 12, 8):
            print(checks(q, math.pi/n))
