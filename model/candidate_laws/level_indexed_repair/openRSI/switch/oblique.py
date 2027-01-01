"""Recover an annulus by angular integration, with independent radial forward times."""

from fractions import Fraction as F
from math import isqrt

SCALE = 10**14


class Box:
    """Nonnegative intervals with outward rounding on an integer grid."""

    def __init__(self, low, high=None):
        high = low if high is None else high
        assert 0 <= low <= high
        self.lo = low * SCALE // 1
        self.hi = -((-high * SCALE) // 1)

    @classmethod
    def grid(cls, lo, hi):
        assert 0 <= lo <= hi
        x = cls(0)
        x.lo, x.hi = lo, hi
        return x

    def __add__(self, other):
        return Box.grid(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Box.grid(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        return Box.grid(self.lo * other.lo // SCALE, -(-self.hi * other.hi // SCALE))

    def __truediv__(self, other):
        assert other.lo > 0
        return Box.grid(self.lo * SCALE // other.hi, -(-self.hi * SCALE // other.lo))

    def sqrt(self):
        upper = isqrt(self.hi * SCALE)
        return Box.grid(isqrt(self.lo * SCALE), upper + int(upper**2 < self.hi * SCALE))

    def contains(self, x):
        return self.lo <= x * SCALE <= self.hi


ONE = Box(1)
LIGHT = F(1)
SLOW = F(9, 25)
THIRD = F(16, 25)
SIN = {LIGHT: F(1, 2), SLOW: F(2, 5), THIRD: F(3, 5)}


def model(y, u):
    # R/R_a=y, N/N_a=2/(1+y), ds/dR=1+y^2/4.
    n = Box(2) / (ONE + y)
    x = ONE + y * y / Box(4)
    speed = (ONE - Box(1 - u) * n * n).sqrt()
    sine = Box(SIN[u]) * Box(u).sqrt() * n / (y * speed)
    cosine = (ONE - sine * sine).sqrt()
    return n, x, speed, sine, cosine


def generate(count):
    times = {u: Box(0) for u in (LIGHT, SLOW)}
    bearings = {u: [] for u in times}
    width = Box(F(1, count))
    for i in range(count):
        y = Box(1 + F(i, count), 1 + F(i + 1, count))
        for u in times:
            n, x, speed, sine, cosine = model(y, u)
            # Half of a reciprocal trip on A's clock.
            times[u] = times[u] + width * x / (n * speed * cosine)
            angle = width * x * sine / (y * cosine)
            bearings[u].append((angle, sine))
    ends = {u: [model(Box(y), u)[3] for y in (1, F(3, 2), 2)] for u in SIN}
    return times, bearings, ends


def square(x):
    return x * x


def infer(times, bearings, ends):
    integrals = {u: Box(0) for u in times}
    eta = Box(0)
    for (angle_l, sine_l), (angle_m, _) in zip(
        bearings[LIGHT], bearings[SLOW], strict=True
    ):
        c2 = square(ends[LIGHT][0] / sine_l)
        integrals[LIGHT] = integrals[LIGHT] + angle_l * c2 / ends[LIGHT][0]
        integrals[SLOW] = integrals[SLOW] + angle_m * c2 / ends[SLOW][0]
        eta = eta + angle_l * (ONE - square(sine_l)).sqrt() / sine_l
    v = integrals[SLOW] * times[LIGHT] / (integrals[LIGHT] * times[SLOW])
    radius = times[LIGHT] / integrals[LIGHT]
    c2, j2 = ([square(s[0] / b) for b in s[1:]] for s in (ends[LIGHT], ends[SLOW]))
    r2 = (c2[1] - square(v) * j2[1]) / (ONE - square(v))
    rate = (r2 / c2[1]).sqrt()
    t = ends[THIRD]
    factor = (square(t[0] / t[1]) - c2[0]) / (j2[0] - c2[0])
    held = c2[1] + factor * (j2[1] - c2[1])
    return eta, v, radius, r2.sqrt(), rate, t[0] / held.sqrt()


def same_paths():
    # At the reference F=1. log c varies by f, log j by 2f.
    # A second massive ray has (j2^2-c^2)/(j^2-c^2)=2 in both fits.
    for lam in (F(-1, 100), F(0), F(1, 100)):
        for y in (F(1), F(3, 2), F(2)):
            c2 = y * y * (1 + 2 * lam * (y - 1))
            j2 = y * y * (1 + 4 * lam * (y - 1))
            for u in (F(1, 4), F(3, 4)):
                r2 = (c2 - u * j2) / (1 - u)
                t = u / (2 - u)
                assert r2 > 0 and (c2 - (1 - t) * r2) / t == 2 * j2 - c2
                assert c2 > (1 - u) * r2 and c2 > (1 - t) * r2
    # h' in exposure is -y*(1-2u)/(1-u) at fixed areal marker.
    assert [-(1 - 2 * u) / (1 - u) * F(15, 4) for u in (F(1, 4), F(3, 4))] == [
        F(-5, 2),
        F(15, 2),
    ]


def main():
    same_paths()
    for n in (64, 2048):
        times, observations, ends = generate(n)
        actual = ends[THIRD].pop()
        eta, v, radius, r, rate, third = infer(times, observations, ends)
        assert v.contains(F(3, 5)) and radius.contains(1) and r.contains(2)
        assert rate.contains(F(2, 3))
        assert third.lo <= actual.lo <= actual.hi <= third.hi
        print("Cells", n)
        for tag, reading in zip(
            ("eta", "speed", "anchor", "radius ratio", "rate", "third sine"),
            (eta, v, radius, r, rate, third),
            strict=True,
        ):
            print(tag, reading.lo / SCALE, reading.hi / SCALE)
        if n == 2048:
            assert rate.hi < F(7, 10) * SCALE and rate.lo > F(63, 100) * SCALE
            assert third.hi < actual.lo + SCALE // 1000
            assert v.hi < F(61, 100) * SCALE and v.lo > F(59, 100) * SCALE
    print("Two opposite area responses checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
