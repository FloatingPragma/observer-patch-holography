"""Recheck the finite rotation and angular-record tests in RECORDS.md.
Only standard library modules. The circle for the finite packet test uses s.
"""
from fractions import Fraction as F
from math import comb, cos, floor, gcd, isqrt, pi, sin, sqrt


def angle_and_packet():
    # Input phases in turns. Both waves translate, the relative reading stays fixed.
    for n in range(3, 23, 2):
        a, b = F(3 * n + 1, 11), F(7 * n - 2, 19)
        def read(x, y):
            return ((n + 1) * x - n * y) % 1, (y - x) % 1
        x, companion = read(a, b)
        assert (x + n * companion) % 1 == a % 1
        assert (x + (n + 1) * companion) % 1 == b % 1
        for shift in [F(3, 19), F(9, 5), F(-5, 8)]:
            assert read(a + n * shift, b + (n + 1) * shift) == (
                x, (companion + shift) % 1)
    # Integral of (1-u^2)^4 from -1 to 1.
    integral = sum(F(2 * comb(4, j) * (-1)**j, 2 * j + 1) for j in range(5))
    assert integral == F(256, 315)
    print("Ten neutral angle pairs. Packet norm and determinant checks passed.")


def atan_bounds(d):
    first = sum(F((-1)**j, (2 * j + 1) * d**(2 * j + 1))
                for j in range(26))
    return first, first + F(1, 53 * d**53)


def first_quarter():
    # Machin identity. The angular detector x in [0,1/4) maps to s in [0,a).
    lo5, hi5 = atan_bounds(5)
    lo239, hi239 = atan_bounds(239)
    plo, phi = 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239
    return F(1, 4) + F(3, 10) / phi, F(1, 4) + F(3, 10) / plo


def arc_certificate(q, alpha_lo, alpha_hi):
    # Check every atom of the common refinement. Separate interval enclosures
    # certify the exact order of the 2q endpoints, including the wrap at zero.
    a_lo, a_hi = first_quarter()
    events = []
    indices = list(range(-(q//2), q - q//2))
    assert sum(map(abs, indices)) == q*q//4
    for j in indices:
        left, right = sorted((j * alpha_lo, j * alpha_hi))
        for lo, hi, change in [(left, right, 1), (left+a_lo, right+a_hi, -1)]:
            assert floor(lo) == floor(hi)
            events.append((lo % 1, hi % 1, change))
    events.sort()
    assert events[0][:2] == (0, 0)
    assert all(events[i][1] < events[i+1][0] for i in range(2*q - 1))
    count = 0
    minimum = maximum = 0
    total = F(0)
    for lo, _, change in events:
        count += change
        minimum = min(count, minimum)
        maximum = max(count, maximum)
        total -= change * lo
    # Floor offsets account exactly for arcs wrapping through zero.
    wraps = round(q * a_lo - total)
    assert abs(q * a_hi - total - wraps) < F(1, 10**20)
    minimum, maximum = minimum + wraps, maximum + wraps
    assert minimum >= q*a_hi-2 and maximum <= q*a_lo+2
    return minimum, maximum


def rotation():
    scale = 10**42
    root = isqrt(5 * scale**2)
    lo, hi = F(root - scale, 2*scale), F(root+1-scale, 2*scale)
    p, q = 1, 2
    while q <= 377:
        assert gcd(p, q) == 1
        assert max(abs(q*lo - p), abs(q*hi - p)) < F(1, q)
        least, most = arc_certificate(q, lo, hi)
        if q == 233:
            epsilon = F(1, 10000)
            bound = F(2, q) + F(q*q//4, q) * epsilon
            print(f"q={q}: {least}..{most} hits. Quarter-scale norm fraction "
                  f"{float(first_quarter()[0]):.9f}. Certificate {float(bound):.9f}.")
        if q % 2:
            # c=1/2, half-circle bias = c/(pi q). Maximal arc defect is
            # 2c |sin(pi q alpha)|/(pi q), bounded above by 1/q^2.
            bias = 1 / (2*pi*q)
            defect = abs(sin(pi * float(q * lo - p))) / (pi*q)
            assert 0 < defect <= 1/(q*q)
            assert bias >= sqrt(defect) / (2*pi) - 1e-14
            assert abs((1 - cos(pi*q)) / (4*pi*q) - bias) < 1e-14
        p, q = q, p+q


def trace_control():
    # Discrete reference packets. For any fixed hidden copy y, the packet on
    # pointer zero has weights g(s0-y)^2. Other normalized copies integrate
    # out. Summing the exact sector masses gives the triangle-inequality bound.
    points, radius, bins = 512, 5, 4
    assert points % bins == 0 and points // bins > 2 * radius
    weights = {j: (radius**2 - j**2)**4 for j in range(1-radius, radius)}
    norm = sum(weights.values())
    trace_bound, affected = 0.0, 0
    for y in range(points):
        by_bin = [0] * bins
        for j, weight in weights.items():
            x = (y + j) % points
            by_bin[x * bins // points] += weight
        parts = [F(p, norm) for p in by_bin if p]
        assert len(parts) in (1, 2) and sum(parts) == 1
        if len(parts) == 2:
            a, b = parts
            assert a * b <= F(1, 4)
            trace_bound += sqrt(a*b) / points
            affected += 1
    assert 0 < affected <= 2*bins*radius
    assert 0 < trace_bound <= bins*radius/points
    print(f"Discrete packets: {affected}/{points} cross bin boundaries. "
          f"Half trace norm at most {trace_bound:.7f}, versus {bins*radius/points:.7f}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    angle_and_packet()
    rotation()
    trace_control()
