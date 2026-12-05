"""Exact arithmetic in the field of twentieth roots of unity, Q(zeta), zeta = exp(i pi/10).

Imported by sky_turn.py. Running it alone runs its self-test and prints one line.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/sky_turn/cyc20.py

An element is 8 rational coefficients of 1, zeta, ..., zeta^7 (the minimal polynomial of zeta is
x^8 - x^6 + x^4 - x^2 + 1). The field holds i = zeta^5, sqrt5 = 1 + 2 zeta^4 - 2 zeta^6, the fifth roots of unity
omega = zeta^4, and the frame lengths |v| = zeta + zeta^-1 = 2 cos 18 and |w| = zeta^3 + zeta^-3 = 2 cos 54.
"""
import cmath
from fractions import Fraction as F
from math import pi


def _reduce(v):
    """Coefficients of x^0..x^9 -> 8 coefficients, with x^8 = x^6 - x^4 + x^2 - 1 and x^9 = x^7 - x^5 + x^3 - x."""
    v = list(v)
    a9, a8 = v[9], v[8]
    v[7] += a9; v[5] -= a9; v[3] += a9; v[1] -= a9
    v[6] += a8; v[4] -= a8; v[2] += a8; v[0] -= a8
    return tuple(v[:8])


class C:
    __slots__ = ("c",)

    def __init__(self, c=(0,) * 8):
        self.c = tuple(F(x) for x in c)

    @staticmethod
    def rat(x):
        return C((F(x), 0, 0, 0, 0, 0, 0, 0))

    @staticmethod
    def zeta(k):
        k %= 20
        sign = 1
        if k >= 10:
            k, sign = k - 10, -1
        v = [F(0)] * 10
        v[k] = F(sign)
        return C(_reduce(v))

    def __add__(self, o):
        return C(tuple(a + b for a, b in zip(self.c, o.c)))

    def __sub__(self, o):
        return C(tuple(a - b for a, b in zip(self.c, o.c)))

    def __neg__(self):
        return C(tuple(-a for a in self.c))

    def __mul__(self, o):
        if not isinstance(o, C):
            o = F(o)
            return C(tuple(a * o for a in self.c))
        v = [F(0)] * 10
        for i, a in enumerate(self.c):
            if a:
                for j, b in enumerate(o.c):
                    if b:
                        k = i + j
                        if k >= 10:
                            v[k - 10] -= a * b
                        else:
                            v[k] += a * b
        return C(_reduce(v))

    __rmul__ = __mul__

    def conj(self):
        v = [F(0)] * 10
        v[0] = self.c[0]
        for k in range(1, 8):
            v[10 - k] -= self.c[k]          # zeta^-k = -zeta^(10-k)
        return C(_reduce(v))

    def zero(self):
        return not any(self.c)

    def __eq__(self, o):
        return self.c == o.c

    def __hash__(self):
        return hash(self.c)

    def value(self):
        return sum(float(a) * cmath.exp(1j * pi * k / 10) for k, a in enumerate(self.c))

    def is_real(self):
        return self == self.conj()

    def inv(self):
        """Inverse by solving the 8 x 8 rational system x * self = 1."""
        cols = [(self * C.zeta(k)).c for k in range(8)]
        A = [[cols[j][i] for j in range(8)] + [F(1 if i == 0 else 0)] for i in range(8)]
        for col in range(8):
            piv = next(r for r in range(col, 8) if A[r][col])
            A[col], A[piv] = A[piv], A[col]
            d = A[col][col]
            A[col] = [x / d for x in A[col]]
            for r in range(8):
                if r != col and A[r][col]:
                    f = A[r][col]
                    A[r] = [x - f * y for x, y in zip(A[r], A[col])]
        return C(tuple(A[i][8] for i in range(8)))

    def q5(self):
        """(a, b) with self = a + b sqrt5, or None if self lies outside Q(sqrt5)."""
        c = self.c
        if c[1] or c[2] or c[3] or c[5] or c[7] or c[4] != -c[6]:
            return None
        b = c[4] / 2
        return c[0] - b, b

    def text(self):
        """Readable exact form: a + b*sqrt(5) where possible, else the coefficient list."""
        ab = self.q5()
        if ab is None:
            return "zeta20:" + ",".join(str(x) for x in self.c)
        a, b = ab
        if not b:
            return str(a)
        if not a:
            return f"{b}*sqrt(5)"
        return f"{a} + {b}*sqrt(5)" if b > 0 else f"{a} - {-b}*sqrt(5)"


ZERO, ONE = C.rat(0), C.rat(1)
I = C.zeta(5)
SQRT5 = C((1, 0, 0, 0, 2, 0, -2, 0))
OMEGA = C.zeta(4)
LEN_V = C.zeta(1) + C.zeta(-1)      # 2 cos 18 degrees = sqrt((5 + sqrt5)/2)
LEN_W = C.zeta(3) + C.zeta(-3)      # 2 cos 54 degrees = sqrt((5 - sqrt5)/2)


def q5(a, b=0):
    return C.rat(a) + SQRT5 * F(b)


def phase_exponent(x):
    """The k in 0..19 with x * zeta^-k real and positive, or None (x = 0 or a phase off the twentieth roots)."""
    if x.zero():
        return None
    for k in range(20):
        y = x * C.zeta(-k)
        if y.is_real() and y.value().real > 0:
            return k
    return None


def selftest():
    assert SQRT5 * SQRT5 == C.rat(5) and I * I == C.rat(-1)
    assert LEN_V * LEN_V == q5(F(5, 2), F(1, 2)) and LEN_W * LEN_W == q5(F(5, 2), F(-1, 2))
    assert OMEGA * OMEGA * OMEGA * OMEGA * OMEGA == ONE and not (OMEGA == ONE)
    x = C((1, 2, -3, F(1, 2), 0, 7, 1, -1))
    assert x * x.inv() == ONE and (x * x.conj()).is_real()
    assert abs((x * x.conj()).value() - abs(x.value()) ** 2) < 1e-12
    assert abs(SQRT5.value() - 5 ** 0.5) < 1e-14 and abs(LEN_V.value() - 1.902113032590307) < 1e-14
    assert all(phase_exponent(C.zeta(k) * F(3, 7)) == k for k in range(20))
    assert q5(2, -3).q5() == (F(2), F(-3)) and C.zeta(1).q5() is None
    for k in range(20):
        assert abs(C.zeta(k).value() - cmath.exp(1j * pi * k / 10)) < 1e-14
        assert C.zeta(k).conj() == C.zeta(-k)


if __name__ == "__main__":
    selftest()
    print("cyc20: exact Q(zeta20) arithmetic self-test passed")
