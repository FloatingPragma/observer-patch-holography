"""Which frequency statements survive adding the coherent blank to the reader?"""

import json

import mpmath as mp
import sympy as sy

from . import check


def test_blank_and_both_orders():
    a, b = sy.symbols("a b", nonzero=True)
    h = sy.sqrt(2) / 2
    zero, beta, other = (
        sy.Matrix([1, 0, 0]),
        sy.Matrix([0, h, -h]),
        sy.Matrix([0, h, h]),
    )

    def norm(z):
        return z * z.subs({a: 1 / a, b: 1 / b})

    for s in (1, -1):
        echo = zero * beta.T + beta * zero.T + s * other * other.T
        U = echo * sy.diag(1, a, b)
        assert U * zero == beta
        assert (
            U**2 * zero - (a + b) * zero / 2 - s * (a - b) * other / 2
        ).expand() == sy.zeros(3, 1)
        results = []
        for j in range(3):
            p = [1 - norm((U**n)[j, j]) for n in (1, 2, 3)]
            results.append(sy.factor(check.determinant(p)))
        assert sy.cancel(results[0] + (a / b - b / a) ** 2 / 8) == 0
        assert sy.cancel(results[1] - results[2].xreplace({a: b, b: a})) == 0


def angle(q, x, g):
    return g * q * (q + 2 * x)


def relative(u, d, x, g):
    return sy.expand(angle(d - u, x, g) - angle(u, x, g))


def test_unchanged_clock_and_changed_blank_phase():
    x = sy.symbols("x", integer=True)
    d, g = -3, sy.Rational(1, 108)
    u = 108 * sy.pi
    common = 108 * sy.pi**2
    for q, old in [(u, 0), (d - u, d)]:
        shift = angle(q, x, g) - angle(old, x, g) - common
        assert sy.simplify(shift / (2 * sy.pi)).is_integer
    assert sy.simplify(common / (2 * sy.pi)).is_irrational
    error = relative(u, d, d - u, g) - relative(0, d, d, g)
    assert sy.simplify(error / (2 * sy.pi)).is_irrational


def test_same_product_spectator():
    u, d, g = sy.symbols("u d g", nonzero=True, real=True)
    m = sy.factor((angle(d, 0, g) - relative(u, d, 0, g)) / (2 * sy.pi))
    n = sy.factor((3 * relative(u, d, 0, g) - relative(u, d, d - u, g)) / (2 * sy.pi))
    assert m == g * d * u / sy.pi and sy.expand(n - g * u * (d - 2 * u) / sy.pi) == 0
    assert sy.cancel(2 * m**2 / (m - n) - g * d**2 / sy.pi) == 0


def test_unknown_gain():
    # Three relative phases agree. The coherent parent standard changes.
    d = -3
    theta = sy.Rational(1, 12)
    L = theta + 6 * sy.pi
    u = d * sy.pi / L
    g = L**2 / (9 * (L - 2 * sy.pi))
    for x, target, turns in [(0, theta, 3), (1, theta / 3, 1), (d - u, 3 * theta, 8)]:
        assert sy.cancel(relative(u, d, x, g) - target - 2 * sy.pi * turns) == 0
    assert 4 < (g * d**2 - theta) / (2 * sy.pi) < 5


def test_two_readers():
    panels = json.loads((check.HERE / "readings.json").read_bytes())["recorded"]
    with mp.workdps(70):
        h = 1 / mp.sqrt(2)
        J = mp.matrix([[0, h, -h], [h, 0.5, 0.5], [-h, 0.5, 0.5]])
        fresh = mp.matrix([0, h, -h])
        for x, predicted in [(0, 0.5859850471), (1, 0.5684380063)]:
            stored = panels["vacancy_side"][str(x)]["clicks"]
            for u in [mp.mpf(0), 108 * mp.pi]:
                a, b = [
                    mp.exp(-mp.j * angle(q, x, mp.mpf(1) / 108)) for q in (u, -3 - u)
                ]
                D = mp.diag([1, a, b])
                for n in (1, 2, 3, 31):

                    def hit(factor):
                        return abs((J * mp.diag([1, 1, factor]) * D**n * fresh)[0]) ** 2

                    z = (2 * hit(1) - 1) + mp.j * (2 * hit(-mp.j) - 1)
                    assert abs(z - mp.exp(-mp.j * n * (9 - 6 * x) / 108)) < mp.mpf(
                        "1e-60"
                    )
                p = [1 - abs(((J * D) ** n)[2, 2]) ** 2 for n in (1, 2, 3)]
                if u:
                    assert abs(check.determinant(p) - predicted) < 1e-10
                else:
                    assert [
                        int(mp.nint(t * panels["denominator"])) for t in p
                    ] == stored


def test_counterfactual_openings():
    from hashlib import sha256

    import numpy as np

    assert sha256(check.ARCHIVE.read_bytes()).hexdigest() == check.SPHERE
    with np.load(check.ARCHIVE, allow_pickle=False) as d:
        r = d["primary_rows"]
        g = [
            {int(j) for t, j in enumerate(js) if r[i, t + 4] >> 4 != 3}
            for i, js in enumerate(d["neighbors"])
        ]
    assert g[726] == {727, 732, 1049} and g[727] == g[732] == {726}
    assert g[1049] == {726, 1051, 1054}
    local = {1049}
    for _ in range(3):
        local |= {j for i in local for j in g[i]}
    u = sy.symbols("u", real=True)
    v = -3 - u
    for spectator, other in [
        (0, {721: 1}),
        (1, {}),
        (v, {721: 1, 724: 1, 1042: 1, 1043: 1, 1048: u}),
    ]:
        q = {1049: -3, 1051: 1, 1054: 1, 732: spectator, **other}
        assert set(q) <= local and sy.expand(sum(q.values())) == 0
        assert sy.expand(sum(q.values()) + 3 + u + v) == 0
