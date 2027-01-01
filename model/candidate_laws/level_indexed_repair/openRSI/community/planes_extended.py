"""Exact linear radical checks for the menu theorem in EXTENDED.md."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


def sign(x):
    return (x > 0) - (x < 0)


def sign_two(a, b, r):
    """Sign of a+b/sqrt(r)."""
    if not a or not b or sign(a) == sign(b):
        return sign(a or b)
    return sign(a) * sign(a * a * r - b * b)


@dataclass(frozen=True)
class L:
    """a+b/sqrt(R2)+c/sqrt(H2), with one pair of radicands per replay."""

    a: F = F()
    b: F = F()
    c: F = F()

    def __add__(self, y):
        if isinstance(y, L):
            return L(self.a + y.a, self.b + y.b, self.c + y.c)
        return L(self.a + y, self.b, self.c)

    __radd__ = __add__

    def __mul__(self, y):
        return L(self.a * y, self.b * y, self.c * y)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def sign(self):
        a, b, c = self.a, self.b, self.c
        s = sign_two(a, b, R2)
        if not s or not c or s == sign(c):
            return s or sign(c)
        return s * sign_two(a * a + b * b / R2 - c * c / H2, 2 * a * b, R2)

    def __lt__(self, y):
        return (self - y).sign() < 0

    def __le__(self, y):
        return (self - y).sign() <= 0

    def __abs__(self):
        return -self if self < 0 else self


def events(A, B):
    X = A[0]
    weak = B[0] == X and B[1] == B[2] == -X
    inner = A[1 if -X * B[3] == 1 else 2]
    return weak, weak and A[3] == A[4] == X and inner == -X


def check_pointwise():
    for signs in product((-1, 1), repeat=9):
        A, B = signs[:5], signs[5:]
        X, Y, Q = A[0], B[0], B[3]
        J = X * Y
        a, g = (A[1] + A[2]) * Y // 2, (A[1] - A[2]) // 2
        c, k = (A[3] + A[4]) * Y // 2, (A[3] - A[4]) // 2
        b, h = (B[1] + B[2]) * X // 2, (B[1] - B[2]) // 2
        score = (
            -6
            + J
            + 2 * a
            + 3 * c
            - b
            + 4 * J * a * b
            - 3 * J * c * b
            + 3 * k * h
            + 2 * g * Q
        )
        assert score <= 4 * events(A, B)[1]
    print("512 pointwise inequalities passed")


def direction(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def check(n):
    global R2, H2
    C, S = direction(F(1, n * n))
    z, v = direction(F(1, n))
    p, B, V = (1 - C) / 2, 1 - S, S * v
    assert C * z == B and 0 < S <= F(1, 8)
    K = C + 2 * B
    R2, H2 = K * K + S * S, (C - B) ** 2 + V * V
    R = L(0, R2)
    menu = [(L(0, K), L(0, S)), (L(z), L(v))]
    initial = None
    for full in (False, True):
        if full:
            menu.append((L(0, 0, C - B), L(0, 0, V)))
            menu.extend(
                (L(x), L(y)) for x, y in (direction(F(i, 64)) for i in range(1, 65))
            )
        H = max((C - B) * x + V * y for x, y in menu)
        delta = S + 2 * p - H
        r = (R - K) * F(1, 2) - delta * F(3, 4)
        if full:
            assert H == L(0, 0, H2) and initial < r
        else:
            assert delta == L(4 * p * S / (1 + S))
            initial = r
        assert 4 * r == -6 + C - B + 2 * R + 3 * H
        t = p - delta * F(1, 4) + r
        w, m = H - 2 * t, 1 - H + t
        d = delta * F(1, 4)
        bob = [(-1, -1, d), (-1, 1, p - d), (1, -1, r), (1, 0, w), (1, 1, m - d)]
        assert all(not mass < 0 for j, b, mass in bob)
        assert sum(mass * j for j, b, mass in bob) == L(C)
        assert sum(mass * b for j, b, mass in bob) == L(B)
        for label, target in zip((-1, 0, 1), (t, w, m)):
            assert sum(mass for j, b, mass in bob if j * b == label) == target
        for x, y in menu:
            U, T = S * y, V * y
            e = min(t, m - B * x, (C - B) * x * F(1, 2))
            ap, az = B * x + e, (C - B) * x - 2 * e
            capacity = m + t - ap - abs(e)
            G = max(T, U - capacity)
            gp, gn = (G + T) * F(1, 2), (G - T) * F(1, 2)
            zp = min(az, w * F(1, 2) - gp)
            hp = min(U - G, m - ap)
            # mass, J*b, h*Q, contribution to a and to g*Q
            rows = [
                (m, 1, 0, ap, hp),
                (t, -1, 0, e, U - G - hp),
                (w * F(1, 2), 0, 1, zp, gp),
                (w * F(1, 2), 0, -1, az - zp, gn),
            ]
            for mass, j, k, a, g in rows:
                assert abs(a) + abs(g) <= mass
            assert sum(a for _, j, k, a, g in rows) == C * x
            assert sum(j * a for _, j, k, a, g in rows) == B * x
            assert sum(g for _, j, k, a, g in rows) == U
            assert sum(k * g for _, j, k, a, g in rows) == T
    print(f"S = {S} passed both sharp bounds and {len(menu)} angle pairs")


if __name__ == "__main__":
    check_pointwise()
    for n in (4, 5, 6, 7, 10, 20, 100, 1000):
        check(n)
