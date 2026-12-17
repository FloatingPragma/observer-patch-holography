"""Check each signed mean against the independently derived exact profile.

The simulated data integrate planar branches. Here all cardinal
polynomials have rational interval endpoints including the distances.
"""

import itertools
import json
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, isqrt

from . import seam_flight as fit
from . import seam_flight_source as prep
from .registration import HERE, digest

S = 10**30
H = Q(1, 8)


def atan(x):
    # Positive x < 1. Use the alternating remainder for 32 terms.
    a = sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(32))
    return a, a + x**65 / 65


def pi():
    x, y = atan(Q(1, 5)), atan(Q(1, 239))
    return 16 * x[0] - 4 * y[1], 16 * x[1] - 4 * y[0]


PI = pi()


def root(v):
    q = isqrt(v.numerator * S * S // v.denominator)
    return Q(q, S), Q(q + 1, S)


def cardinal(lo, hi):
    """Centred degree-11 cardinal spline, via truncated powers."""
    if lo >= 6 or hi <= -6:
        return Q(0), Q(0)
    a = b = Q(0)
    for i in range(13):
        c = Q((-1) ** i * comb(12, i), factorial(11))
        u = c * max(lo + 6 - i, 0) ** 11
        v = c * max(hi + 6 - i, 0) ** 11
        a += min(u, v)
        b += max(u, v)
    return max(a, Q(0)), b


def transverse(t, r):
    # Differentiate the ideal cone twice with respect to r² and
    # divide by two. Both temporal quadratures are compact splines.
    def pulse(n):
        return sum(
            (-1) ** j * comb(12, j) * max(0, (t - r) / H + 6 - j) ** (11 - n)
            for j in range(13)
        ) / (H ** (n + 1) * factorial(11 - n))

    return (3 * pulse(0) / r**5 + 3 * pulse(1) / r**4 + pulse(2) / r**3) / 8


@cache
def profile(t, r2):
    lo, hi = root(r2)
    u, v = cardinal((t - hi) / H, (t - lo) / H)
    return u * PI[0] / (hi * H), v * PI[1] / (lo * H)


def make():
    data = json.loads(fit.DATA.read_bytes())
    raw = json.loads((HERE / "seam_flight.json").read_bytes())
    assert data["input"] == digest(HERE / "seam_window.py")
    assert data["sectors"] == digest(HERE / "../conformal_path/normal_translation.py")
    assert raw["means_sha256"] == digest(fit.DATA)
    assert raw["time_denominator"] == fit.SCALE
    n = 0
    biggest = Q(0)
    local = Q(0)
    gap = Q(10)
    for h, (delta, rho, gains) in prep.PAIRS.items():
        table = data["trials"][h]
        lead = raw["links"][h]["common_lead"]
        assert lead[0] <= Q(delta) * fit.SCALE <= lead[1]
        for direction, who in enumerate(["L", h]):
            rows = table[who]
            dest = rows["receiver"]
            gain = Q(gains[direction])
            times = [
                Q(t, data["local_writes_per_unit"][dest]) - (-1) ** direction * Q(delta)
                for t in data["local_waits"][dest]
            ]
            assert times[0] + 6 * H < rho
            if who == "L":
                for t, m in zip(times, rows["transverse"], strict=True):
                    z = gain * transverse(t, Q(rho))
                    for k in PI:
                        local = max(local, abs(k * z - Q(m, data["local_digits"])))
            assert all(b - a == H for a, b in itertools.pairwise(times))
            for k, measured in rows["means"].items():
                a, b = map(Q, prep.FILTERS[k])
                gap = min(gap, times[0] - abs(a) - abs(b) - 6 * H)
                # Retain all nonzero terms of both profiles.
                ranges = [Q(rho) ** 2 + (a - b) ** 2]
                if k == "even":
                    ranges.append(Q(rho) ** 2 + (a + b) ** 2)
                assert max(ranges) < (times[-1] - 6 * H) ** 2
                assert Q(rows["correlation_control"][k], data["digits"]) > Q(1, 20)
                for t, m in zip(times, measured, strict=True):
                    bounds = [profile(t, r) for r in ranges]
                    for side in [0, 1]:
                        z = sum(q[side] for q in bounds) * gain / len(bounds)
                        biggest = max(biggest, abs(Q(m, data["digits"]) - z))
                    n += 1
    assert gap == Q(7, 32) and n == 600
    assert biggest < Q(51, 10**9)
    assert local < Q(1, 10**9), float(local)
    # Any real smooth cutoff equal to 1 below 128 in |p| and
    # between 0 and 1 above has this bound on the response change.
    tail = Q(16**12, 5 * prep.BAND**10)
    assert tail < Q(48, 10**9)
    assert biggest + tail + Q(19, 10**7) < fit.ERROR
    # Same nonnegative normalized spatial mollifier at both stations.
    # Each transverse leg has angle-integrated weight r²/2.
    # The two-leg weight at E is at most E⁵/120. The translation
    # loss of the mollifier pair is at most epsilon² E².
    radius = Q(1, 2**26)
    smoothing = radius**2 * 16**8 / 160
    assert smoothing < Q(6, 10**9)
    assert local + smoothing + Q(3, 10**9) < Q(1, 10**8)
    return {
        "fit_sha256": digest(HERE / "seam_flight.json"),
        "checked_signed_samples": n,
        "additional_local_samples": 50,
        "transverse_radius": str(radius),
        "transverse_smoothing_ceiling": str(smoothing),
        "local_error_below": "1/1000000000",
        "minimum_gap": str(gap),
        "first_tag_response": 0,
        "first_tag_real_overlap_above": "1/20",
        "maximum_residual_below": "51/1000000000",
        "spatial_band_error_ceiling": str(tail),
        "remaining_allowance": "19/10000000",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
