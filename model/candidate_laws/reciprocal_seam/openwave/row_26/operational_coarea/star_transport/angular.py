"""Polynomial verification of the leading response for every incident direction."""

from sympy import (
    Matrix,
    Rational as Q,
    diag,
    expand,
    eye,
    kronecker_product,
    rem,
    sqrt,
    symbols,
    zeros,
)

from .carrier import require


def identity():
    c, s = symbols("c s", real=True)

    def reduce(value):
        return expand(rem(expand(value), s**2 + c**2 - 1, s))

    def check(expr):
        require(all(reduce(v) == 0 for v in expr), "Angular identity failed")

    rot = Matrix([[c, -s], [s, c]])
    arms = [
        rot @ v
        for v in (Matrix([1, 0]), Matrix([-1, sqrt(3)]) / 2, Matrix([-1, -sqrt(3)]) / 2)
    ]
    angular = Matrix(
        [[0, -2 / sqrt(6)], [1 / sqrt(2), -1 / sqrt(6)], [1 / sqrt(2), 1 / sqrt(6)]]
    )
    charge = [eye(2) - 4 * u.T @ u for u in (angular.row(i) for i in range(3))]
    dipole = sum((a[0] * q for a, q in zip(arms, charge, strict=True)), zeros(2))
    check(dipole @ dipole - 4 * eye(2))
    check([dipole.trace()])
    C = c**3 - 3 * c * s**2
    S = 3 * c**2 * s - s**3
    for sign in (-1, 1):
        projector = (eye(2) - sign * dipole / 2) / 2
        K = zeros(4)
        Y = zeros(4, 1)
        for i, a in enumerate(arms):
            p = (angular.row(i) @ projector @ angular.row(i).T)[0]
            check([3 * p - 1 - sign * a[0]])
            q = 1 - 4 * p
            z = 1 + 8 * p
            for j, b in enumerate(arms):
                if i == j:
                    continue
                d = -b
                delta = ((a + d).T @ diag(1, -1) @ (a + d) - a.T @ diag(1, -1) @ a)[0]
                K += kronecker_product(Matrix([[Q(1, 16), q / 4], [q / 4, z]]), d @ d.T)
                Y -= sign * delta * Matrix.vstack(q * d / 4, z * d)
        K = K.applyfunc(reduce)
        D = K[2:, 2:]
        check([D.det() - 117, D.trace() - 22])
        B = Matrix.hstack(eye(2), -K[:2, 2:] @ D.adjugate() / 117)
        check(B @ K[:, 2:])
        check(K[:2, :2] - 3 * eye(2) / 16)
        check(4 * B @ Y - Matrix([33 + 6 * sign * C, 6 * sign * S]) / 13)
        check([(B @ K @ B.T)[0, 0] - (37 + 2 * sign * C) / 208])


if __name__ == "__main__":
    identity()
    print("Verified both source signs on the whole unit circle.")
