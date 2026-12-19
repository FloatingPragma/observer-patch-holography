"""Exact angular polynomial checks for a real scalar of degree at most two."""

from math import prod
import sympy as s


def proof():
    x, y, z, a, b = s.symbols("x y z a b")
    n = (x, y, z)
    diagonal = (a, b, -a - b)
    r2 = x * x + y * y + z * z
    q = sum(t * v**2 for t, v in zip(diagonal, n, strict=True))
    q2 = sum(t**2 * v**2 for t, v in zip(diagonal, n, strict=True))
    H = (
        q * q
        - s.Rational(4, 7) * r2 * q2
        + s.Rational(2, 35) * r2**2 * sum(t * t for t in diagonal)
    )
    lap = sum(s.diff(H, v, 2) for v in n)
    if s.expand(lap) != 0:
        raise ArithmeticError("degree-four component")

    def integral(p):
        value = 0
        for powers, c in s.Poly(p, *n).terms():
            if any(e % 2 for e in powers):
                continue
            value += c * s.Rational(
                prod(prod(range(1, e, 2)) for e in powers),
                prod(range(1, sum(powers) + 2, 2)),
            )
        return s.factor(value)

    qq = integral(q * q)
    hh = integral(H * H)
    if s.expand(49 * hh - 36 * qq**2) != 0:
        raise ArithmeticError("angular invariant")
    # Hessian on the unit sphere differs from projected Euclidean Hessian
    # only by a pure trace. Contract with the other trace-free tensor.
    P = s.eye(3) - s.Matrix(n) * s.Matrix(n).T
    d = s.Matrix([s.diff(q, v) for v in n])
    U = (2 * d * d.T - q * s.hessian(q, n)) / 3
    V = s.hessian(H, n)

    def inner(A, B):
        return integral(s.trace(A * P * B * P) - s.trace(A * P) * s.trace(B * P) / 2)

    if s.expand(inner(U, V) - 30 * hh) != 0 or s.expand(inner(V, V) - 180 * hh) != 0:
        raise ArithmeticError("stress projection")
    return qq, hh


if __name__ == "__main__":
    print(proof())
