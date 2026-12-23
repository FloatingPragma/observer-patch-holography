"""Direct tensor check in u,v,x,y coordinates, units with light speed one."""

from itertools import product
import sympy as s


def audit():
    u, v, x, y = s.symbols("u v x y", real=True)
    G = s.symbols("G", positive=True)
    f = s.Function("f")(u)
    b = s.Function("b")(u)
    d = s.diff(f, u)
    H = -4 * s.pi * G * d**2 * (x * x + y * y) + b * (x * x - y * y)
    g = s.Matrix([[H, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    assert g.det() == -1
    inv = g.inv()
    X = (u, v, x, y)
    J = range(4)

    def der(expr, i):
        return s.diff(expr, X[i])

    C = {
        (i, j, k): s.simplify(
            sum(
                inv[i, other]
                * (der(g[other, k], j) + der(g[other, j], k) - der(g[j, k], other))
                for other in J
            )
            / 2
        )
        for i, j, k in product(J, repeat=3)
    }

    def curvature(i, j, k, other):
        return s.simplify(
            der(C[i, other, j], k)
            - der(C[i, k, j], other)
            + sum(C[i, k, r] * C[r, other, j] - C[i, other, r] * C[r, k, j] for r in J)
        )

    ric = s.Matrix(4, 4, lambda j, other: sum(curvature(i, j, i, other) for i in J))
    scalar = (inv * ric).trace()
    grad = s.Matrix([der(f, i) for i in J])
    stress = grad * grad.T - g * (grad.T * inv * grad)[0] / 2
    assert scalar == 0 and ric == 8 * s.pi * G * stress
    assert sum(der((inv * grad)[i], i) for i in J) == 0
    velocity = s.Matrix([1, s.Rational(1, 2), 0, 0])
    center = {x: 0, y: 0}
    assert (velocity.T * g * velocity)[0].subs(center) == -1
    for i in J:
        assert (
            sum(
                C[i, j, k] * velocity[j] * velocity[k] for j, k in product(J, repeat=2)
            ).subs(center)
            == 0
        )
    R = s.Matrix(
        2,
        2,
        lambda i, j: sum(
            curvature(i + 2, a, j + 2, c) * velocity[a] * velocity[c]
            for a, c in product(J, repeat=2)
        ),
    )
    assert R == s.diag(4 * s.pi * G * d * d - b, 4 * s.pi * G * d * d + b)
    return dict(
        determinant=-1,
        ricci_uu=str(ric[0, 0]),
        scalar=0,
        wave_operator=0,
        reference_geodesic_norm=-1,
        transverse_tides=[str(R[i, i]) for i in range(2)],
    )


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), indent=2))
