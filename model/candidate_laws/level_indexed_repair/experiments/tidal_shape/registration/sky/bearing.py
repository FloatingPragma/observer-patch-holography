"""Exact free-ray controls for the angle and two later returns. No measured clock inputs."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


def ray(b, length, offset, send, receive):
    # Positive offset places the sender ahead of the receiver along Z.
    assert -1 / b < send < receive < 0
    du = (1 / send - 1 / receive) / (b * b)
    dv = receive - send - 2 * offset
    assert du > 0 and dv > 0 and du * dv == length**2
    f = -1 / (b * receive)
    x = 2 * f * length / (f * f * dv + du)
    z = (du - f * f * dv) / (f * f * dv + du)
    assert x * x + z * z == 1
    k = x / (1 + z)
    assert k == b * length / (1 - receive / send)
    assert 2 * offset / receive == b * length * (k - 1 / (k - b * length))
    return x, z


def return_at(b, length, send, delay):
    # First leg from the null equation, without the measured angle.
    x = b * length
    det = x * x + 4

    root = Q(isqrt(det.numerator), isqrt(det.denominator))
    assert root**2 == det
    rate = ((root - x) / 2) ** 2
    receipt = rate * send
    ray(b, length, 0, send, receipt)
    emission = receipt + delay
    received = rate * emission
    ray(b, length, 0, emission, received)
    return received


def test(b, t):
    rate = t * t
    x = (1 - rate) / t
    length = x / b
    # Independent earlier beacon pair. Read only their sky directions.
    bearings = [ray(b, length, 0, w, w * rate) for w in (-Q(4, 5) / b, -Q(3, 5) / b)]
    assert bearings[0] == bearings[1]
    cosine, z = bearings[0]
    assert z < 0 and -2 * z / cosine == x
    prediction = ((1 + z) / (1 - z)) ** 2
    # Opposite transverse partners with separation phi. cos(phi) fixes
    # tan(phi/4)^4 via the positive cosine of half the angle.
    cos_phi = z * z - cosine * cosine
    assert (1 + cos_phi) / 2 == z * z
    first, second = -rate / (3 * b), -rate / (4 * b)
    assert -3 * rate / (5 * b) < first < second
    h = rate**2 / (100 * b)
    for delay in (0, h):
        d1 = return_at(b, length, first, delay)
        d2 = return_at(b, length, second, delay)
        assert (d2 - d1) / (second - first) == prediction
        other = return_at(b, length, second, delay + h)
        assert other - d2 == rate * h > 0
    # At each sign of the offset choose two different rate fractions
    # and solve for actual emission times with those rates.
    for sign in (-1, 1):
        values = []
        rlist = [rate / n if sign > 0 else 1 - (1 - rate) / n for n in (2, 3)]
        coeff = [-((1 - r) ** 2 - x * x * r) / (2 * (1 - r)) for r in rlist]
        offset = sign * min(map(abs, coeff)) / (4 * b)
        for r, factor in zip(rlist, coeff, strict=True):
            send = offset / factor
            recv = r * send
            cosine, z = ray(b, length, offset, send, recv)
            values.append((recv, cosine / (1 + z)))
        (a, k), (d, last) = values
        assert a != d and k != last
        assert 2 * abs(offset) * abs(1 / a - 1 / d) == x * abs(k - last) * (
            1 + 1 / ((k - x) * (last - x))
        )


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    n = 0
    for b, t in product(
        (Q(1, 17), Q(2, 3), Q(1), Q(8)), (Q(i, 33) for i in range(1, 33))
    ):
        test(b, t)
        n += 1
    assert n == 128
    print(n, "transverse predictions and", 2 * n, "longitudinal controls")


if __name__ == "__main__":
    check()
