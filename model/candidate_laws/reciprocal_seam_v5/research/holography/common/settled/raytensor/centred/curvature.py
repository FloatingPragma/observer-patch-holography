"""Recover the central geometry from native sign rates and differentiate its exact reader."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sy

from .. import panel
from ..matter import equal

# z is the clock normalization. E is the drive after equal attenuation.
z, E = sy.symbols("z E", real=True)
eta = sy.diag(-1, 1, 1, 1)
p = sy.Matrix([1, sy.Rational(3, 5), sy.Rational(4, 5), 0])
IDEAL = 4 / (3 * sy.pi)
DRIVE = sy.Rational(7, 128) ** 2 / 36


def instruments():
    """All coefficients of the admitted raw mean, from the registered finite pilot rule."""
    manifest = (
        Path(__file__).parent
        / "../../../../../../cloud/receipts/level202-r13952/manifest.json"
    )
    assert (
        sha256(manifest.read_bytes()).hexdigest()
        == equal.SHA
        == panel.sky.registration()["manifest"]
    )
    stations, _, masses = panel.design()
    v = np.array([[F(float(x)) for x in a] for a in stations], dtype=object)
    weights = np.array(
        [a / n for a, n in zip(masses, (1, 24, 24, 8), strict=True) for _ in range(n)],
        dtype=object,
    )
    i = np.eye(3, dtype=int)
    g = (v * v).sum(axis=1)
    assert weights @ (4 - g) == F(7, 2)
    assert all(weights @ v == 0)
    assert np.array_equal(3 * (v.T * weights) @ v, (weights @ (1 - g)) * i)
    frames = []
    for f in panel.settings():
        passed, raw = panel.observe(f, False)
        # The actual filter words have dyadic rates times tenths.
        b = np.array(
            [F(round(10240 * float(x)), 10240) / f.gain for x in raw], dtype=object
        )
        h = (v @ b / 3) ** 2
        w = weights * h
        lam = b @ b
        assert sum(w) == lam / 54
        assert F(2, 7) * (w @ (4 - g)) == lam / 56
        assert all(w @ v == 0)
        quadratic = F(2, 7) * (3 * (v.T * w) @ v - (w @ (1 - g)) * i)
        assert np.array_equal(quadratic, np.outer(b, b) / 252)
        n = sy.Matrix(f.normal)
        axis = n[1:, :]
        boost = sy.Matrix.vstack(axis.T, sy.eye(3) + axis * axis.T / (1 + n[0]))
        assert n.dot(p) == sy.Rational(round(10240 * float(passed)), 10240) / f.gain
        assert boost.T * eta * boost == sy.eye(3) and boost.T * eta * n == sy.zeros(
            3, 1
        )
        assert boost.T * p == sy.Matrix(b), (f.normal, boost.T * p, b)
        frames.append((n, sy.Matrix(b)))
    return frames


def opening(s, B):
    # Difference from a fresh central admitted pilot, and the two independent confirmations.
    a = sy.S.Half - E * B**2 / 28
    agree = a * a / (a * a + (1 - a) ** 2)
    return sy.S.Half + z * s / 2 * (agree - sy.S.Half)


def directional_hessian():
    # Arbitrary ambient tangent in graph coordinates at O. Differentiate before using Q(0).
    t = sy.Symbol("t")
    v = sy.Matrix(sy.symbols("v:4"))
    s = sy.sqrt(1 - t**2 * v.dot(eta * v))
    q = opening(s, t * p.dot(v))
    assert q.subs(t, 0) == sy.S.Half and q.diff(t).subs(t, 0) == 0
    h = sy.hessian(sy.expand(q.diff(t, 2).subs(t, 0) / 2), list(v))
    assert h == -z * E * p * p.T / 14
    return h


def tensor(h, full):
    """No field equation. Both candidate metrics have zero first derivatives at O."""

    def second(i, j, k, l):
        # Graph metric 2 Q (eta + ds ds), optional 2 dQ dQ/[Q(1-Q)].
        value = 2 * eta[i, j] * h[k, l] + eta[i, k] * eta[j, l] + eta[i, l] * eta[j, k]
        return value + int(full) * 8 * (h[i, k] * h[j, l] + h[i, l] * h[j, k])

    def riem(i, j, k, l):
        return sy.expand(
            (
                second(i, l, j, k)
                + second(j, k, i, l)
                - second(i, k, j, l)
                - second(j, l, i, k)
            )
            / 2
        )

    r = {idx: riem(*idx) for idx in product(range(4), repeat=4)}
    ric = sy.Matrix(4, 4, lambda i, k: sum(eta[j, j] * r[i, j, k, j] for j in range(4)))
    sc = sy.trace(eta * ric)
    assert sc == 12
    return r, ric - 3 * eta, ric + (3 - sc / 2) * eta


def common():
    frames = instruments()
    h = directional_hessian()
    r, c, j = tensor(h, False)
    assert tensor(h, True) == (r, c, j)
    assert c == j == z * E * p * p.T / 7
    values = []
    planes = []
    for n, b in frames:
        local = -z * E * b * b.T / 14
        trace = -2 * sy.trace(local)
        assert n.dot(j * n) == trace == z * E * b.dot(b) / 7
        values.append(b.dot(b))
        planes.append(-local[1, 1] - local[2, 2])
    assert (
        planes[1] == planes[2] == r[2, 3, 2, 3] - 1 == z * E * sy.Rational(16, 25) / 14
    )
    rows = sy.Matrix(
        [
            [n[i] * n[k] * (1 + int(i != k)) for i, k in panel.interval.MONOMIALS]
            for n, b in frames
        ]
    )
    assert rows[:10, :].det() != 0
    inferred = rows[:10, :].inv() * sy.Matrix(values[:10])
    assert inferred == sy.Matrix([p[i] * p[k] for i, k in panel.interval.MONOMIALS])
    assert rows[10, :].dot(inferred) == values[10] == sy.Rational(1681, 1225)
    lift = sy.Matrix([7, 7, -7]) / 16
    assert frames[-1][1].dot(lift) ** 2 == sy.Rational(49, 80) ** 2
    return values


def displaced():
    """A common event of the rest and two X cuts. The source is a sharp null ray."""
    s, B = sy.symbols("s B")
    # Compute the two-jet in E first. Differentiation in s,B preserves its order.
    q = opening(s, B).series(E, 0, 3).removeO().expand()
    assert q == sy.S.Half - E * z * s * B**2 / 28
    v = q - sy.S.Half
    f = v - v**2
    point = {s: sy.sqrt(3) / 2, B: sy.Rational(2, 5)}
    # The ambient rest normal n has ds(n)=0 and dB(n)=1.
    lapse_gap = 8 * q.diff(B) ** 2
    fs, fb = f.diff(s), f.diff(B)
    hess_n = f.diff(B, 2) + s * fs + B * fb
    square = (1 - s * s) * fs**2 - 2 * s * B * fs * fb - B**2 * fb**2
    wave = (
        (1 - s * s) * f.diff(s, 2)
        - 2 * s * B * f.diff(s, B)
        - B**2 * f.diff(B, 2)
        - 4 * (s * fs + B * fb)
    )
    defect = (-2 * hess_n + 2 * fb**2 - 2 * wave - square - 3 * (2 * q - 1)) * (
        1 - 2 * v
    ) - z * E * s * (1 - 6 * B**2) / 7

    def series(expr):
        p2 = sy.Poly(expr.subs(point), E)
        return sy.factor(sum(p2.nth(j) * E**j for j in range(3)))

    return series(lapse_gap), series(defect)


def shell():
    """Equal-volume area on coordinate spheres, using the actual two/three-mark powers."""
    r, t, x, a, h = sy.symbols("r t x a h")
    # r=sin chi.  t is the cosine with the boost-transformed polarization.
    u = -a * sy.sqrt(1 - r * r) * r * r * t * t / (1 + h * r**4 * t**4)

    def averaged(expr, n):
        terms = expr.series(r, 0, n + 1).removeO().expand()
        return sy.integrate(terms, (t, -1, 1)) / 2

    area = averaged(r * r * (1 + u), 8)
    vol = sy.integrate(
        averaged(r * r * (1 + u) ** sy.Rational(3, 2) / sy.sqrt(1 - r * r), 8), r
    )

    def coefficient(poly, moving, order):
        # Only the coefficient at this order is needed. Retain the truncated series.
        total = 0
        for (degree,), weight in sy.Poly(poly, r).terms():
            if degree <= order:
                power = [sy.S.One] + [sy.S.Zero] * (order - degree)
                for _ in range(degree):
                    power = [
                        sum(
                            c * power[k - j + 1]
                            for j, c in moving.items()
                            if j <= k + 1
                        )
                        for k in range(len(power))
                    ]
                total += weight * power[-1]
        return total.expand()

    moving = {1: sy.S.One}
    for j in (3, 5, 7):
        vacuum = vol.expand().coeff(r, j + 2).subs(a, 0)
        moving[j] = vacuum - coefficient(vol, moving, j + 2)
    result = sum(x**k * coefficient(area, moving, k) for k in (2, 4, 6, 8))
    odd = (result - result.subs(a, -a)) / 2
    predicted = -2 * a * x**4 * sy.sqrt(1 - x * x) / 15
    return sy.factor((odd - predicted).series(x, 0, 9).removeO() / x**8)


if __name__ == "__main__":
    print("Central normal factors:", common())
    print("Clock discrepancy and normal residual through degree two:", displaced())
    print("Paired rim half-difference residual at degree eight:", shell())
