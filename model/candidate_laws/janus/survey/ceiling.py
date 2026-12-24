"""Strict local ceiling for an interval of fixed gains on the masked survey."""

from fractions import Fraction as F
from math import comb, factorial, atanh, log
from itertools import accumulate
from .interval import Poly, rational
from .fisher import curvature
from .tensor import quadratic

H = F(1, 6)
LO, HI = F(1997, 2000), F(4999, 5000)
Z = Poly(0, 1)


def product_poly(items):
    out = Poly(1)
    for item in items:
        out = out * item
    return out


def remove_endpoint(p, count):
    """Divide by (1-x)^count, checking each remainder exactly."""
    for _ in range(count):
        assert sum(p) == 0
        p = Poly(*list(accumulate(p))[:-1])
    return p


def axial():
    n, d = (remove_endpoint(p, 3) for p in rational(H))
    b = n.d() * d - n * d.d()
    c = 2 * b * d + 4 * Z * (b.d() * d - 2 * b * d.d())
    # d>0 and -971000 < Rzz < 0 on 0 ≤ z² ≤ 1.
    proof = [p.positive(F(1)) for p in (d, c + 971000 * d * d * d, -1 * c)]
    assert 1 / (1 - LO * LO) > F(971000, 3500)
    # atanh(LO) < 3.6 by a truncated lower bound on exp(7.2).
    assert sum(F(36, 5) ** i / factorial(i) for i in range(20)) > (1 + LO) / (1 - LO)
    assert -curvature(H, LO)[1] / 3800 > F(18, 5)
    # atanh(HI) > 13/3 since ln(2)=2 atanh(1/3)>2/3.
    assert (1 + HI) / (1 - HI) > 2**13 and -curvature(H, HI)[1] / 3500 < F(13, 3)
    return proof


def small_gain():
    # At the largest gain 1/4000, B(z)=atanh(z)+R'(z)/4000 has B' of sign p(z²).
    n, d = (remove_endpoint(p, 3) for p in rational(H))
    b = n.d() * d - n * d.d()
    c = 2 * b * d + 4 * Z * (b.d() * d - 2 * b * d.d())
    p = 4000 * d * d * d + Poly(1, -1) * c
    signs = []
    for j in range(len(p)):
        t = sum(p[i] * comb(len(p) - 1 - i, j - i) for i in range(j + 1))
        assert t != 0
        signs.append("+" if t > 0 else "-")
    assert "".join(signs) == "+" * 34 + "-" * 8 + "+"
    lo, hi = F(9974, 10000), F(9975, 10000)
    assert p.at(0) > 0 > p.at(lo * lo) and p.at(hi * hi) > 0
    # atanh(lo)>ln(768)/2=8 atanh(1/3)+atanh(1/2).
    assert (1 + lo) / (1 - lo) > 768
    lower = sum((8 * F(1, 3) ** i + F(1, 2) ** i) / i for i in (1, 3, 5, 7))
    assert lower > F(332, 100) > F(326, 100) > -curvature(H, hi)[1] / 4000
    return "".join(signs)


def denominator():
    """On the z axis, D clears g and K=det(D g)."""
    law = [(F(1), H), (F(1, 5), 1 - H)]
    factors = {r: Poly(1, 0, -r) for r in (1, F(1, 5), F(1, 25))}
    d = product_poly(factors.values())
    p = q = Poly(0)
    for i, w in law:
        for j, v in law:
            term = w * v * i * product_poly(t for r, t in factors.items() if r != i * j)
            p = p + term
            q = q + j * term
    k = q * (p * p - Z * Z * q * q)
    return product_poly([k] * 4 + [d] * 3)


def interpolate(nodes, values):
    """Exact Newton divided differences, with distinct nodes."""
    poly, base = Poly(0), Poly(1)
    for i, z in enumerate(nodes):
        poly = poly + values[0] * base
        base = base * Poly(-z, 1)
        values = [
            (b - a) / (nodes[k + 1 + i] - nodes[k])
            for k, (a, b) in enumerate(zip(values[:-1], values[1:], strict=True))
        ]
    return poly


def transverse():
    """Recover a degree ≤75 polynomial by its values, with a reflected-axis check."""
    den = denominator()
    nodes = [F(i, 39) for i in range(-38, 38)]
    values = []
    for z in nodes:
        r, dr, ddr = quadratic((0, 0, z), (1, 1, 0))
        assert dr == 0 and r == curvature(H, z)[0]
        values.append(den.at(z) * ddr / 2)
    poly = interpolate(nodes, values)
    assert len(poly) <= 76
    for z in (LO, F(999, 1000), HI):
        for sign in (1, -1):
            ddr = quadratic((0, 0, z), (1, sign, 0))[2]
            assert poly.at(sign * z) == den.at(z) * ddr / 2
    # R++ > -170 and R-- > -360000 over 0 ≤ z < 1.
    reflected = Poly(*(c * (-1) ** i for i, c in enumerate(poly)))
    assert F(170, 3500) < F(1, 2) and F(360000, 3500) < 1 / (1 - LO)
    return [
        remove_endpoint(p, 7).positive(F(1))
        for p in (170 * den + poly, 360000 * den + reflected)
    ]


def example():
    z = F(999, 1000)
    r, dr, ddr, _ = curvature(H, z)
    gain = -atanh(float(z)) / float(dr)
    assert 1 / 3800 < gain < 1 / 3500
    slopes = [quadratic((0, 0, z), (1, s, 0))[2] / 2 for s in (1, -1)] + [ddr]
    entropy = [-1 / (1 + z), -1 / (1 - z), -1 / (1 - z * z)]
    per_match = F(1 + z, 4)
    per_miss = F(1 - z, 4)
    score = (
        -2 * per_match * log(per_match) - 2 * per_miss * log(per_miss) - gain * float(r)
    )
    uniform = log(4) - 1.5 * gain
    assert score < uniform
    return dict(
        z=str(z),
        gain=gain,
        scalar=float(r),
        derivative=float(dr),
        scalar_hessian=list(map(float, slopes)),
        score_hessian=[
            float(a) - gain * float(b) for a, b in zip(entropy, slopes, strict=True)
        ],
        score=score,
        uniform_score=uniform,
    )


def certificate():
    return dict(
        gain=["1/3800", "1/3500"],
        z=[str(LO), str(HI)],
        axial_coefficients=axial(),
        cutoff_signs=small_gain(),
        transverse_coefficients=transverse(),
        example=example(),
    )


if __name__ == "__main__":
    print(certificate())
