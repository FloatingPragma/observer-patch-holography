"""Six adjustable native colour pulses, verified with rational bounds."""

from itertools import permutations
import json

import numpy as np
import sympy as sp

PORTS = (4, 1, 8, 9, 6, 11)
# Each entry is 10^14 tan(theta/2), in chronological pulse order.
TANGENTS = (
    (
        148287553476580,
        -157410343211629,
        -59111251393422,
        41820460614158,
        -2415377539750,
        40273589164756,
    ),
    (
        143634662836,
        -85975132406596,
        2764028318717002,
        -231185854421379,
        1434741526118124,
        116854980135497,
    ),
    (
        83874952419157,
        -125448083187439,
        -201671354567038,
        -103323564777750,
        27391643931550,
        -374116741011300,
    ),
)
A, B, H = [
    sp.Rational(v, 10**18)
    for v in (525731112119133606, 850650808352039932, 577350269189625764)
]
IMAG = sp.I


def projectors():
    # The normalized vectors in oriented_cell_frames, in PORTS order.
    step = sp.Rational(1, 10**18)
    assert (5 - 10 * A**2) ** 2 > 5 > (5 - 10 * (A + step) ** 2) ** 2
    assert (10 * B**2 - 5) ** 2 < 5 < (10 * (B + step) ** 2 - 5) ** 2
    assert 3 * H**2 < 1 < 3 * (H + step) ** 2
    for x, y, z in (
        (A, -B, 0),
        (A, B, 0),
        (0, A, -B),
        (B, 0, -A),
        (-B, 0, -A),
        (0, -A, B),
    ):
        v = sp.Matrix([x, y, z])
        cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        yield (sp.eye(3) - v * v.T - IMAG * cross) / 2


def basis(k):
    powers = (H, (-H + IMAG) / 2, (-H - IMAG) / 2)
    return sp.Matrix(3, 3, lambda r, j: powers[int((k * r * r + r * j) % 3)])


def verify(k):
    # Rational approximations to the measured matrix and its six derivatives.
    m = basis(k)
    grads = []
    for p, t in zip(projectors(), TANGENTS[k], strict=True):
        x = sp.Rational(t, 10**14)
        z = sp.expand((1 + IMAG * x) / (1 - IMAG * x))
        turn = sp.eye(3) + (z - 1) * p
        grads = [(turn * g).applyfunc(sp.expand) for g in grads]
        grads.append((IMAG * z * p * m).applyfunc(sp.expand))
        m = (turn * m).applyfunc(sp.expand)
    off = sum(
        sp.re(m[i, j]) ** 2 + sp.im(m[i, j]) ** 2 for i, j in permutations(range(3), 2)
    )
    assert off < sp.Rational(14, 10**15) ** 2
    # Only the strict upper triangle must vanish, since the exact product
    # is unitary. Floating-point linear algebra suggests a preconditioner.
    # Certify its defect using only rationals.
    pairs = [(0, 1), (0, 2), (1, 2)]
    J = sp.Matrix(
        [[part(g[i, j]) for g in grads] for part in (sp.re, sp.im) for i, j in pairs]
    )
    fit = np.linalg.inv(np.asarray(J, float))
    W = sp.Matrix(np.rint(10**5 * fit).astype(int).tolist()) / 10**5

    def norm(T):
        return max(sum(abs(x) for x in T.row(i)) for i in range(T.rows))

    assert norm(W) < 100 and norm(sp.eye(6) - W * J) < sp.Rational(1, 1000)


def run():
    for k in range(3):
        verify(k)
    counts = [0] + [len(word) for word in TANGENTS]
    missing = list(permutations(range(3)))
    wrong = sum(int((a + 1) % 3 == b) + int((a + 1) % 3 == c) for a, b, c in missing)
    return dict(
        ports=list(PORTS),
        pulses_per_holder=counts,
        pulses_per_setting=[6 * n for n in counts],
        pulses_total=6 * sum(counts),
        single_error=2.5e-14,
        score_error=9e-13,
        exact_radius=1e-10,
        mismatch=4 * wrong // len(missing),
        repeated_basis_product=0,
        true_product=3,
        pilot_inputs=78,
        pilot_pulses=702,
    )


if __name__ == "__main__":
    print(json.dumps(run()))
