"""Exact dark-effect spectra on 1, 3, conjugate 3 and adjoint 8."""

from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def matrix(n, entry):
    return tuple(tuple(entry(i, j) for j in range(n)) for i in range(n))


def combine(*terms):
    return matrix(len(terms[0][1]), lambda i, j: sum(k * m[i][j] for k, m in terms))


def transpose(a):
    return tuple(zip(*a, strict=True))


def multiply(a, b):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col, strict=True)) for col in transpose(b))
        for row in a
    )


def realify(real, imag):
    return matrix(
        6,
        lambda i, j: real[i % 3][j % 3]
        if i // 3 == j // 3
        else (-1 if i < 3 else 1) * imag[i % 3][j % 3],
    )


def check():
    unit = matrix(6, lambda i, j: int(i == j))
    zero = matrix(3, lambda i, j: 0)
    gates = []
    for a, b in ((0, 1), (1, 2)):
        d = matrix(3, lambda i, j: (3 if i in (a, b) else 5) * int(i == j))
        x = matrix(3, lambda i, j: 4 * int((i, j) in ((a, b), (b, a))))
        y = matrix(3, lambda i, j: 4 * (int((i, j) == (a, b)) - int((i, j) == (b, a))))
        gates.extend((realify(d, x), realify(combine((1, d), (1, y)), zero)))
    for u in gates:
        assert multiply(transpose(u), u) == combine((25, unit))

    # Each u is FIVE times its complex unitary, in the real block basis.
    # 20 times the sum of the four fundamental dark-port effects.
    fund = combine((40, unit), *[(-1, v) for u in gates for v in (u, transpose(u))])
    assert fund == matrix(6, lambda i, j: (8, 16, 8)[i % 3] * int(i == j))

    def adj(u, m):
        v = transpose(u)
        return combine(
            (50, m),
            (-1, multiply(multiply(u, m), v)),
            (-1, multiply(multiply(v, m), u)),
        )

    basis = [((1, 1, 1), 0), ((1, 0, -1), 64), ((1, -2, 1), 192)]
    states = [(matrix(3, lambda i, j: diag[i] * int(i == j)), e) for diag, e in basis]
    for a, b in permutations(range(3), 2):
        states.append(
            (
                matrix(3, lambda i, j: int((i, j) == (a, b))),
                80 if abs(a - b) == 2 else 104,
            )
        )
    for m, e in states:
        packed = realify(m, zero)
        # 100 times the adjoint sum. These nine independent complex matrix
        # directions span 3 x 3, including the singleton identity matrix.
        assert combine(*[(1, adj(u, packed)) for u in gates]) == combine((e, packed))
        if e == 64:
            for u in gates:
                q = adj(u, packed)
                overlap = sum(
                    a * b
                    for row, col in zip(q, packed, strict=True)
                    for a, b in zip(row, col, strict=True)
                )
                norm = sum(a * a for row in packed for a in row)
                assert F(overlap, 100 * norm) == F(4, 25)

    # Exact finite-enrollment sensitivities for a pure nonsinglet, independent
    # settings and trials, and an inclusive unit-efficiency detector.
    for dark, n in ((F(1, 10), 29), (F(4, 25), 18)):
        assert (1 - dark) ** n < F(1, 20) <= (1 - dark) ** (n - 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    paid = HERE.parents[4] / "openwave/baryon_binding/singlet/phase_probe/read.py"
    result = run_path(str(paid))["check"]()
    assert (result["exposures"], result["paidThresholdReports"]) == (336, 8752)
    print(
        "Sharp mean dark floors on the supplied colour transports: 1/10 for 3 and conjugate 3, 4/25 for 8."
    )
    print(
        "Reverified 8,752 scalar pickup reports. That protocol applies no controlled colour transport to its enrolled target."
    )
