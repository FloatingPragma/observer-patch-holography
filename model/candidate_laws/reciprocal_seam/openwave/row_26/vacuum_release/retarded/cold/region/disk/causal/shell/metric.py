"""Independent first variations of area, volume, geodesic motion and curvature."""

import argparse
import json
from pathlib import Path

import sympy as s

t, x, y, z = s.symbols("t x y z", real=True)
R = s.symbols("R", positive=True)
X = s.Matrix([x, y, z])
r2 = X.dot(X)
coords = (t, x, y, z)
eta = s.diag(-1, 1, 1, 1)
tangent = s.eye(3) - X * X.T / R**2
HERE = Path(__file__).resolve().parent


def integral(p, ball=False):
    """Divide each integral by 4 pi. Integrands may contain R and t."""
    result = 0
    for powers, coeff in s.Poly(p, x, y, z).terms():
        if any(i % 2 for i in powers):
            continue
        n = sum(powers)
        moment = s.prod(s.factorial2(i - 1) for i in powers) / s.factorial2(n + 1)
        result += coeff * moment * R ** (n + 2) * (R / (n + 3) if ball else 1)
    return s.expand(result)


def metric(potential, shift, space):
    return s.Matrix([[potential, *shift], *shift.row_join(space).tolist()])


def fields(h):
    """Linear curvature from Christoffels. Acceleration uses zero background velocity."""

    def gamma(k, i, j):
        return (
            eta[k, k]
            * (
                h[k, i].diff(coords[j])
                + h[k, j].diff(coords[i])
                - h[i, j].diff(coords[k])
            )
            / 2
        )

    def ricci(i, j):
        return sum(
            gamma(k, i, j).diff(coords[k]) - gamma(k, i, k).diff(coords[j])
            for k in range(4)
        )

    ric = s.Matrix(4, 4, ricci)
    G = ric - eta * (eta * ric).trace() / 2
    acc = s.Matrix([-gamma(k, 0, 0) for k in range(1, 4)])
    return G.applyfunc(s.expand), ric[0, 0], acc


def read(h):
    G, ric00, acc = fields(h)
    K, P = G[0, 0], G[1:, 1:]
    spatial = h[1:, 1:]
    volume = integral(spatial.trace(), True) / 2
    area = integral((tangent * spatial).trace()) / 2
    # Differentiate the induced metric of the released surface. Material labels
    # start at rest. Each geodesic moves by acc*d_tau**2/2 in the chart.
    jac = acc.jacobian(X)
    second = spatial.diff(t, 2) + jac + jac.T
    released = s.expand(integral((tangent * second).trace()) / (4 * R))
    coord = s.expand(integral(X.dot(acc)) / R**3)
    mass = integral(K, True)
    moment = integral((R**2 - r2) * K / 2, True)
    rim = integral(X.dot(P * X) / R)
    pressure = integral(P.trace(), True)
    assert s.expand(2 * volume - R * area - moment) == 0
    assert s.expand(moment.diff(t, 2) - rim + pressure) == 0
    assert s.expand(integral(ric00, True) + R**2 * coord + volume.diff(t, 2)) == 0
    assert s.expand(released - coord - area.diff(t, 2) / (2 * R)) == 0
    assert s.expand(2 * R**2 * released + mass + rim) == 0
    return dict(
        energy=mass,
        boundary=rim,
        integrated_trace=pressure,
        survey=2 * volume - R * area,
        coordinate=coord,
        released=released,
        static_shortcut=s.expand(-(mass + pressure) / (2 * R**2)),
    )


def polynomial(q):
    # Isotropic rest curvature plus time-dependent shear, shift and tidal terms.
    v = s.Matrix([x, -y, 0])
    shear = s.Matrix([[x * y, z**2, x], [z**2, -x * y, y], [x, y, 0]])
    return metric(
        -r2 + (1 + t) * (x**2 - y**2),
        q * t * X + t**2 * v + t * s.Matrix([y * z, x * z, x * y]),
        (t**2 - r2) * s.eye(3) + (t + t**2) * shear,
    )


def compact(b):
    # C1 match at 1 to h00 = 2b/r, hii = 2/r. Interior strain has nonzero trace integral.
    u = (1 - r2) ** 3
    shape = s.diag(1, 2, 3)
    return metric(
        b * (3 - r2) + t * x * y * u, t * X * u, (3 - r2) * s.eye(3) + t**2 * u * shape
    )


def outside(b):
    potential = 2 / s.sqrt(r2)
    G, _, acc = fields(metric(b * potential, s.zeros(3, 1), potential * s.eye(3)))
    assert s.simplify(G[0, 0]) == 0
    assert G.subs(b, 1).applyfunc(s.simplify) == s.zeros(4)

    # Derive both contractions, then verify that their axial values give the mean.
    def radial(expr):
        axis = s.simplify(expr.subs({x: R, y: 0, z: 0}))
        assert s.simplify(expr - axis.subs(R, s.sqrt(r2))) == 0
        return axis

    strain = acc.jacobian(X)
    contracted = (tangent.subs(R**2, r2) * (strain + strain.T)).trace()
    rim = R * radial(X.dot(G[1:, 1:] * X))
    return R * radial(contracted) / 4, rim


def tilted():
    # Probe the evolving region where radial flux is present.
    G, _, _ = fields(compact(1))
    G = G.subs({x: s.Rational(1, 2), y: 0, z: 0, t: 1})

    def contraction(sign):
        u = s.Matrix([2, sign * s.sqrt(3), 0, 0])
        assert u.dot(eta * u) == -1
        return s.expand(u.dot(G * u))

    plus, minus = contraction(1), contraction(-1)
    k = G[0, 0]
    recovered = s.expand((plus + minus - 8 * k) / 6)
    assert recovered == G[1, 1] and plus != minus
    return dict(
        rest=k, plus=plus, minus=minus, normal=recovered, one_boost=(plus - 4 * k) / 3
    )


def run():
    q = s.Symbol("q")
    gauge = metric(0, t * X, t**2 * s.eye(3))
    b = s.Symbol("b")
    dynamic = read(compact(b))
    inside = {k: s.expand(v.subs(R, 1)) for k, v in dynamic.items()}
    # Extend the unit ball survey using ONLY the exterior spatial metric.
    shell_volume = 3 * (R**2 - 1) / 2
    shell_area = 2 * R
    survey = s.expand(inside["survey"] + 2 * shell_volume - R * shell_area + 2)
    radii = (2, 3)
    f, g = [survey.subs(R, r) for r in radii]
    mass = 2 * (g - f) / (radii[1] ** 2 - radii[0] ** 2)
    accel, rim = outside(b)
    assert mass == inside["energy"] and rim == inside["boundary"]
    assert s.expand(2 * R**2 * accel + mass + rim) == 0
    return dict(
        polynomial=read(polynomial(q)),
        gauge=read(gauge),
        tilted=tilted(),
        interior=inside,
        exterior=dict(survey=survey, energy=mass, boundary=rim, released=accel),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.loads(json.dumps(run(), default=lambda x: str(s.factor(x))))
    if args.verify:
        if not __debug__:
            raise RuntimeError("Assertions required")
        assert data == json.loads((HERE / "metric.json").read_text())
        print("Verified dynamic shell identities and independent two-cut release.")
    else:
        print(json.dumps(data, indent=2))
