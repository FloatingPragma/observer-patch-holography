"""An exact identification of the eight readable angular components."""

import numpy as np
from sympy import QQ, sqrt as radical

from ..return_vote import instrument, law
from ..return_vote.frames import opposite


def check():
    """All operations in the certificate use the ordered port coordinates in the law."""
    k = QQ.algebraic_field(radical(5))
    root = k.convert(radical(5))
    g = (root + 1) / 2
    one = k.one
    zero = k.zero

    def axis(row, phi):
        return np.array(
            [one * v if abs(v) == 1 else phi * (v // 2) for v in row], dtype=object
        )

    v = np.array([axis(row, g) for row in law.vertices])
    dual = np.array([axis(row, 1 - g) for row in law.vertices])
    eye = np.array([[one if i == j else zero for i in range(3)] for j in range(3)])

    # Three times the real part, and the unnormalized cross-product matrix.
    def real_m(x):
        return np.array(
            [
                [root * eye[i, j] - 3 * (g - 1) * x[i] * x[j] for j in range(3)]
                for i in range(3)
            ]
        )

    def cross(x):
        a, b, c = x
        return np.array([[zero, -c, b], [c, zero, -a], [-b, a, zero]], dtype=object)

    a, b = list(map(real_m, v)), list(map(cross, v))

    def comm(x, y):
        return x @ y - y @ x

    # A transported unit contrast of the even sector witnesses the obstruction.
    f = np.zeros(12, dtype=int)
    f[1] = f[opposite[1]] = 1
    f[0] = f[opposite[0]] = -1
    raw = instrument.A0[0, :12, :12] @ f
    far = instrument.A1[0, :12, :12] @ f
    left, right = dual.T @ raw.astype(object), dual.T @ far.astype(object)
    assert any(value != zero for value in right)
    assert all(x + (1 - g) * y == zero for x, y in zip(left, right, strict=True))
    assert any(x + g * y != zero for x, y in zip(left, right, strict=True))

    # A pulse cannot preserve the odd and even norms separately. Use the
    # native pair 1,4 and multiply both contrasts by 4 (3 + u dot v).
    gram = (v @ v.T) * (one / (2 + g))
    odd = gram[1] + gram[4]
    even = np.array(
        [a * b - gram[1, 4] / 3 for a, b in zip(gram[1], gram[4], strict=True)]
    )
    near = instrument.A0[0, :12, :12].astype(object) @ even
    outer = instrument.A1[0, :12, :12].astype(object) @ even
    assert 5 * (odd @ (near + outer * (1 - g))) == 8 * one

    # Integer arrays give the two coefficients in Z[phi]. Check both parts
    # of each bracket, clearing sqrt(phi+2) and the factors of three.
    for i, j in np.ndindex(12, 12):

        def combination(m):
            result = np.full((3, 3), zero, dtype=object)
            for h in range(12):
                near = int(instrument.A0[i, h, j])
                other = int(instrument.A1[i, h, j])
                if near or other:
                    result += m[h] * (near + (1 - g) * other)
            return result

        r = comm(a[i], b[j]) + comm(b[i], a[j])
        s = comm(b[i], b[j]) * 9
        assert np.array_equal(2 * combination(a), r * (g - 1))
        assert np.array_equal(
            18 * combination(b), s * (g - 1) - comm(a[i], a[j]) * root
        )
    return 144


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(check())
