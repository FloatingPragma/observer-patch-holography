"""Certify a mass-ratio floor from intervals on three weighted Born yields."""

from fractions import Fraction as F
from math import prod, sqrt


def lower_moment_ratio(cuts, intervals):
    """Outward bounds on M0*M2/M1**2 with s=1-x as the moment variable."""
    assert len(cuts) == len(intervals) == len(set(cuts)) == 3
    assert all(0 < u < 1 for u in cuts)
    assert all(0 < lo <= hi for lo, hi in intervals)
    lo_m, hi_m = [], []
    for k in range(3):
        lower = upper = F(0)
        for u, (lo, hi) in zip(cuts, intervals, strict=True):
            c = (1 - 1 / u) ** k / prod(1 - v / u for v in cuts if v != u)
            lower += min(c * lo, c * hi)
            upper += max(c * lo, c * hi)
        lo_m.append(max(0, lower))
        hi_m.append(upper)
    assert min(hi_m) > 0
    return max(1, lo_m[0] * lo_m[2] / hi_m[1] ** 2)


def threshold(r):
    """For r>=1 the moment-ratio threshold needed for a mass span above r."""
    return ((r + 1 / r) / 2) ** 2


def main():
    settings = list(map(F, ("0.6", "0.99995", "0.99999")))
    central = list(map(F, ("0.59232542", "1.18790828", "1.93816000")))
    x = [1 - (2 * m / 250) ** 2 for m in (0.51099895, 105.6583755)]
    for u, y in zip(settings, central, strict=True):
        expected = sum(sqrt(t) * (1 - t * t) / (1 - float(u) * t) for t in x)
        assert abs(expected - float(y)) < 5.1e-9
    for percent, floor in ((1, 194), (5, 151), (9, 117)):
        eps = F(percent, 100)
        ranges = [(y * (1 - eps), y * (1 + eps)) for y in central]
        k = lower_moment_ratio(settings, ranges)
        assert threshold(F(floor)) < k < threshold(F(floor + 1))
        assert k == lower_moment_ratio(
            settings, [(7 * lo, 7 * hi) for lo, hi in ranges]
        )
        print(
            f"For simultaneous ±{percent}% yield intervals the mass span exceeds {floor}:1."
        )
    # The inequality is attainable. Under the tilted measure below the
    # smaller and larger squared masses have weights proportional to h and l.
    low, high = F(1, 12), F(3, 4)

    def observed(u):
        return sum(
            weight * prod(1 - v * (1 - s) for v in settings) / (1 - u * (1 - s))
            for s, weight in ((low, high), (high, low))
        )

    exact = [observed(u) for u in settings]
    assert lower_moment_ratio(settings, [(y, y) for y in exact]) == threshold(F(3))
    single = [1 / (1 - u * (1 - low)) for u in settings]
    assert lower_moment_ratio(settings, [(y, y) for y in single]) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
