"""Certify a neighbourhood of three successive point readings in the closure.

The integer vectors below are witnesses for a uniform inverse test on a
phase box. No phase in this calculation is applied to the mark. The only
variables in a release are the two nonnegative counts of five visits.
See the proof in the observer spacetime paper for the density argument.
"""

import itertools
import json

import sympy as sy
from flint import acb, acb_mat, acb_poly, arb, arb_mat, ctx, nmod_poly

from . import joined_range as r
from .registration import HERE, digest

# Coefficients of 8 times each monic polynomial, constant first.
SIX = ((-8, 0), (6, 18), (26, -2), (0, -35), (-26, -2), (-6, 18), (8, 0))
TWO = ((-8, 0), (0, 12), (8, 0))
PRIMES = ((13, 5), (29, 12), (53, 23), (113, 15))
CENTRE = (
    688715450511696,
    -2113177867304454,
    1592456140236095,
    3213794438356065,
    2250911449712937,
    -91947612780016,
    -2359875813127245,
    1816519671974290,
    2226170224003257,
    -2601145788494385,
    1398580987126122,
    -5005293406238429,
)
START = (18263048, 812203594, -44472888)
STEP = (109500321, -333700693, 27372991)
B, C = 1, 2


def period():
    layers = json.loads((HERE / "end_map.json").read_bytes())["layers"]
    m = sy.eye(9)
    for k in range(1, 6):
        for ab in layers[k % 5]:
            i, j = map(r.NAMES.index, ab)
            a, b = m[i, :], m[j, :]
            m[i, :] = ((1 - sy.I) * a + (1 + sy.I) * b) / 2
            m[j, :] = ((1 - sy.I) * b + (1 + sy.I) * a) / 2
    m = m.applyfunc(sy.expand)
    assert (m * m.H).applyfunc(sy.expand) == sy.eye(9)
    z = sy.Symbol("z")

    def polynomial(coeff):
        return sum((a + b * sy.I) * z**i for i, (a, b) in enumerate(coeff)) / 8

    assert (
        sy.expand(m.charpoly(z).as_expr() - (z - 1) * polynomial(SIX) * polynomial(TWO))
        == 0
    )
    return m


def splitting():
    out = []
    for p, i in PRIMES:
        assert sy.isprime(p) and (i * i + 1) % p == 0
        a, b = (
            nmod_poly([(x + i * y) % p for x, y in coeff], p) for coeff in (SIX, TWO)
        )
        both = a * b
        assert both.gcd(both.derivative()).degree() == 0
        degrees = [sorted(h.degree() for h, _ in f.factor()[1]) for f in (a, b)]
        out.append([p, i, *degrees])
    assert [row[2:] for row in out] == [
        [[6], [2]],
        [[6], [1, 1]],
        [[1, 5], [1, 1]],
        [[1, 2, 3], [1, 1]],
    ]
    return out


def matrix(m):
    def exact(x):
        a, b = (v * 64 for v in x.as_real_imag())
        assert a.is_Integer and b.is_Integer
        return acb(int(a), int(b)) / 64

    return acb_mat([[exact(v) for v in row] for row in m.tolist()])


def finite(m, rows):
    """Directly enclose one pair of counts found by screening the expected means."""
    f = matrix(m)
    q = 1 / arb(5).sqrt()
    gain = abs((f**390)[C, B]) ** 2
    assert arb(".1966") < gain < arb(".1967")

    def rounded(v):
        n = round(float(v) * 10**6)
        assert abs(v * 10**6 - n) < arb(".5")
        return n

    cuts = []
    for k in range(3):
        a, b = f ** (302 + k), f ** (88 - k)
        alpha = [a[j, B] * b[C, j] for j in range(9)]
        total = sum(alpha)
        w = [(z / total).real for z in alpha]
        x = [sum(u * v[j] for u, v in zip(w, rows, strict=True)) for j in range(3)]
        h = sum(x)
        moment = sum(u * sum(i * i for i in v) for u, v in zip(w, rows, strict=True))
        bias = (1 + q) * (moment - sum(i * i for i in x)) - q * h * (1 - h)
        assert arb(".1") < h < arb(".9") and arb("-.02") < bias < arb("-.007")
        cuts.append([rounded(v) for v in [*x, bias]])
    return {
        "counts": [302, 86],
        "gain_millionths": rounded(gain),
        "position_offset_millionths": cuts,
    }


def projectors(m):
    def roots(coeff):
        roots = acb_poly([acb(a, b) for a, b in coeff]).roots(tol=1e-32)
        roots.sort(key=lambda z: float(z.arg()))
        assert len(roots) + 1 == len(coeff)
        assert all(a.arg() < b.arg() for a, b in itertools.pairwise(roots))
        return roots

    z = roots(SIX) + roots(TWO) + [acb(1)]

    f = matrix(m)
    identity = acb_mat([[int(i == j) for j in range(9)] for i in range(9)])
    projections = []
    for j, x in enumerate(z):
        a = identity
        for k, y in enumerate(z):
            if j != k:
                assert abs(x - y) > arb(".07")
                a = a * (f - identity * y) * (1 / (x - y))
        projections.append(a)
    return z, projections


def waves(spectrum, angles, cut, launch):
    # Return the column from B or row into C, followed by its six derivatives.
    roots, projections = spectrum
    phi = angles[:5] + [-sum(angles[:5]), angles[5], -angles[5], arb(0)]
    basis = []
    for z, p, h in zip(roots, projections, phi, strict=True):
        a = (acb(0, h)).exp() * z**cut
        basis.append([a * (p[i, B] if launch else p[C, i]) for i in range(9)])
    total = [sum(v) for v in zip(*basis, strict=True)]
    diff = [
        [acb(0, 1) * (u - v) for u, v in zip(basis[j], basis[k], strict=True)]
        for j, k in [(0, 5), (1, 5), (2, 5), (3, 5), (4, 5), (6, 7)]
    ]
    return total, diff


def evaluate(spectrum, rows, t):
    q = 1 / arb(5).sqrt()
    out = []
    jac = []
    for k in range(3):
        a, da = waves(spectrum, t[:6], k, True)
        b, db = waves(spectrum, t[6:], 2 - k, False)
        alpha = [u * v for u, v in zip(a, b, strict=True)]
        amp = sum(alpha)
        assert abs(amp) ** 2 > arb(".12")
        w = [(v / amp).real for v in alpha]

        def location(w):
            return [
                sum(u * v[j] for u, v in zip(w, rows, strict=True)) for j in range(3)
            ]

        def radius(w):
            return sum(u * sum(i * i for i in v) for u, v in zip(w, rows, strict=True))

        x = location(w)
        h = sum(x)
        out.extend(
            x + [(1 + q) * (radius(w) - sum(u * u for u in x)) - q * h * (1 - h)]
        )
        deriv = []
        for d, l in [(v, b) for v in da] + [(v, a) for v in db]:
            ds = [u * v for u, v in zip(d, l, strict=True)]
            den = sum(ds)
            dw = [
                ((v - z * den / amp) / amp).real for v, z in zip(ds, alpha, strict=True)
            ]
            dx = location(dw)
            dbias = (1 + q) * (
                radius(dw) - 2 * sum(u * v for u, v in zip(x, dx, strict=True))
            ) - q * (1 - 2 * h) * sum(dx)
            deriv.append(dx + [dbias])
        jac.extend([list(row) for row in zip(*deriv, strict=True)])
    return arb_mat([[u] for u in out]), arb_mat(jac)


def norm(a):
    return max(
        sum(abs(a[i, j]) for j in range(a.ncols())).upper() for i in range(a.nrows())
    )


def survey():
    data = json.loads(r.PLAN.read_bytes())
    rows = data["surveys"]["ACEFG"]["centred_at_B"]
    assert rows == data["surveys"]["BDHI"]["centred_at_B"]
    assert all(sum(v) in (0, 1) for v in rows)
    for e, (a, b) in data["surveys"]["ACEFG"]["squared"].items():
        i, j = map(r.NAMES.index, e)
        d = [x - y for x, y in zip(rows[i], rows[j], strict=True)]
        assert (a, b) == (sum(x * x for x in d), sum(x * x for x in d) - sum(d) ** 2)
    return rows


def certify(spectrum, rows):
    xy = [
        [(arb(a) + k * v) / 10**9 for a, v in zip(START, STEP, strict=True)] + [arb(0)]
        for k in range(3)
    ]
    target = arb_mat([[u] for x in xy for u in x])
    t = [arb(i) / 10**15 for i in CENTRE]
    y, j = evaluate(spectrum, rows, t)
    m = j.inv()
    box = [s + arb(0, "1e-6") for s in t]
    _, dj = evaluate(spectrum, rows, box)
    identity = arb_mat([[int(i == k) for k in range(12)] for i in range(12)])
    return norm(m), norm(m * (y - target)), norm(identity - m * dj)


def make():
    m = period()
    rows = survey()
    with ctx.workprec(160):
        spectrum = projectors(m)
        a, b, c = certify(spectrum, rows)
        assert a < 46 and b < arb("1e-12") and c < arb(".5"), (a, b, c)
        assert arb("1e-12") + 46 * arb("1e-8") + arb(".5e-6") < arb("1e-6")
        sample = finite(m, rows)
    return {
        "manifest_sha256": json.loads(r.PLAN.read_bytes())["manifest_sha256"],
        "ruler_sha256": digest(r.PLAN),
        "cycle_degrees": splitting(),
        "phase_times_1e15": CENTRE,
        "phase_radius": "1e-6",
        "position_times_1e9": START,
        "increment_times_1e9": STEP,
        "image_radius": "1e-8",
        "inverse_norm_below": 46,
        "centre_error_below": "1e-12",
        "contraction_below": ".5",
        "C_gain_above": ".12",
        "finite_example": sample,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
