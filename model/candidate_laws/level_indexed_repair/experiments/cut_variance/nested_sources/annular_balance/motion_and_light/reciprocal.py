"""Reciprocal angular calibration on synthetic static spherical controls."""
from fractions import Fraction as F
from math import isqrt


class Box:
    """Closed rational bounds. The only rounding is outwards at a square root."""

    def __init__(self, low, high=None):
        self.lo = F(low)
        self.hi = self.lo if high is None else F(high)
        if self.hi < self.lo:
            raise ValueError("Reversed endpoints.")

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Box(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        v = [i*j for i in (self.lo, self.hi) for j in (other.lo, other.hi)]
        return Box(min(v), max(v))

    def __truediv__(self, other):
        if other.lo <= 0 <= other.hi:
            raise ValueError("Unresolved denominator.")
        return self * Box(1/other.hi, 1/other.lo)

    def sqrt(self):
        if self.lo <= 0:
            raise ValueError("Unresolved root separation.")

        def bound(v, upper):
            n, d = v.numerator, v.denominator
            if isqrt(n)**2 == n and isqrt(d)**2 == d:
                return F(isqrt(n), isqrt(d))
            scale = 1 << 96
            return F(isqrt(n*scale**2//d) + int(upper), scale)

        return Box(bound(self.lo, False), bound(self.hi, True))


def measure(values, error):
    if error < 0 or min(values) <= error:
        raise ValueError("Need positive squared sine ratios.")
    return tuple(Box(x-error, x+error) for x in values)


def coefficients(arm):
    yf, ys, zf, zs = arm
    dy, dz = ys-yf, zs-zf
    if (dy*dz).hi >= 0:
        raise ValueError("Need two resolved opposite gaps.")
    return yf/dy, zf/dz, Box(1)/(dy*dz)


def calibrate(first, second):
    x, y, d = coefficients(first)
    u, v, e = coefficients(second)
    m = (v-y)/(x-u)
    b = y+m*x
    if m.lo <= 0:
        raise ValueError("Need a negative slope.")
    total = x+u+(d-e)/(m*(x-u))
    product = total*x-x*x-d/m
    gap = (total*total-Box(4)*product).sqrt()
    p, big_p = (total-gap)/Box(2), (total+gap)/Box(2)
    q, big_q = b-m*big_p, b-m*p
    if min(p.lo, q.lo, (big_p-p).lo, (big_q-q).lo) <= 0:
        raise ValueError("Unresolved or unphysical speeds.")
    return p, big_p, q, big_q


def predict(launch, forward):
    yf, ys = forward
    p, big_p, q, big_q = launch
    c, r = yf-p*(ys-yf), yf-big_p*(ys-yf)
    if min(c.lo, r.lo) <= 0:
        raise ValueError("Unresolved squared ratios.")
    dz = (Box(1)/c-Box(1)/r)/(big_q-q)
    zf = Box(1)/c+q*dz
    if min(zf.lo, (zf+dz).lo) <= 0:
        raise ValueError("A reverse probe cannot reach the other endpoint.")
    return zf, zf+dz, c, r/c, r


def tracks(t, r, a, b):
    # Independent generation from energy and angular momentum. t and r are
    # squared lapse and radius ratios. The speed variables are kappa, not v.
    def ray(k, lapse, radius):
        v2 = 1/(1+k)
        energy2 = 1/(1-v2)  # Launch lapse normalized to one.
        assert energy2 > lapse > 0
        return radius*(energy2/lapse-1)/(energy2-1)

    return tuple(ray(k, t, r) for k in a) + tuple(ray(k, 1/t, 1/r) for k in b)


def check():
    a, b = (F(1), F(3)), (F(1, 2), F(2))
    arms = [(F(9, 8), F(4)), (F(4, 5), F(9, 4)),
            (F(16, 15), F(4)), (F(1), F(7))]
    rows = [tracks(t, r, a, b) for t, r in arms]
    first, second, held, flat = [measure(row, 0) for row in rows]
    fit = calibrate(first, second)
    assert all(x.lo == x.hi == target for x, target in zip(
        fit, (F(1, 2), F(1), F(1, 3), F(1))))
    for (t, r), row in zip(arms, rows):
        prediction = predict(fit, measure(row[:2], 0))
        for x, target in zip(prediction, (*row[2:], r/t, t, r)):
            assert x.lo == x.hi == target

    # In the held case the clock period ratio squared is 16/15. The
    # reciprocal squared ratio applies to frequencies from the same emitter.
    assert rows[2] == (F(7, 2), F(3), F(11, 40), F(3, 10))
    assert rows[2][2:] != rows[1][2:]
    t, r = arms[2]
    assert (r/t, t, r) == (F(15, 4), F(16, 15), 4)

    # One observer at radius 1 sends the same two launches to radii 2 and 3.
    # The held case belongs to the static lapse profile 1-2/(17 R).
    tc = F(49, 45)
    third = tracks(tc, F(9), a, b)
    _, _, _, clock, radius = predict(fit, measure(third[:2], 0))
    assert radius.lo == radius.hi == 9
    assert clock.lo == clock.hi == 1+(t-1)*(1-F(1, 3))/(1-F(1, 2))
    assert clock.lo != 1+(t-1)*2  # Constant radial slope.

    # An exact conformal rival repeats both A launches, varying the B pair.
    for (t, r), row in zip(arms, rows):
        other = (t+1)/2
        shifted_b = tuple(k*(1+1/t) for k in b)
        assert tracks(other, r*other/t, tuple(2*k for k in a), shifted_b) == row
        assert (other == t) == (t == 1)
    assert b[0]*(1+1/arms[0][0]) != b[0]*(1+1/arms[1][0])

    error = F(1, 10**8)
    ranges = calibrate(*(measure(row, error) for row in rows[:2]))
    bounds = predict(ranges, measure(rows[2][:2], error))
    for x, target in zip(bounds, (*rows[2][2:], F(15, 4), F(16, 15), 4)):
        assert x.lo < target < x.hi
        assert x.hi-x.lo < F(1, 1000)
    assert bounds[3].lo > (1+F(16, 15))/2
    assert bounds[0].hi < bounds[1].lo
    # Degenerate, equal-lapse, reversed speed labels and inadequate resolution.
    for wrong in (first, flat, (*second[:2], second[3], second[2]),
                  measure(rows[1], F(1, 10))):
        try:
            calibrate(first, wrong)
        except ValueError:
            continue
        raise AssertionError("Accepted an invalid or unresolved calibration.")
    print("Synthetic two-arm calibration predicts reverse bearings, light and clocks.")
    print("Clock ratio squared at the held station, enclosing interval",
          float(bounds[3].lo), float(bounds[3].hi))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
