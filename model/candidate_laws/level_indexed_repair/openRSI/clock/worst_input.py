"""Exact controls for a rank-two challenge after two-anchor calibration."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

ANCHOR = run_path(str(Path(__file__).with_name("two_anchors.py")))
recover = ANCHOR["recover"]
predict = ANCHOR["predict"]


def frame(d):
    """Images (x,y,z) on levels 0,1 with all extra populations added to 0."""
    poles = [1, -1] + [1] * (d - 2)
    out = [(0, 0, z) for z in poles]
    for j, k in combinations(range(d), 2):
        active = int((j, k) == (0, 1))
        z = F(poles[j] + poles[k], 2)
        for x, y in [(active, 0), (-active, 0), (0, active), (0, -active)]:
            out.append((x, y, z))
    assert len(out) == 2 * d**2 - d
    return out


def readings(u, v, x, y, z):
    return (
        (u * (7 + y) / 8) ** 2,
        (F(1, 2) + F(7, 32) * y) ** 2 + F(1, 16) * x**2,
        u**2 + v**2 * z**2,
    )


def certificate(u, v):
    assert u**2 + v**2 == 1 and F(4, 5) <= u <= 1
    assert F(1, 2) + F(7, 32) + F(1, 4) == F(31, 32)
    peak = u**2 * F(33, 64)
    # Both sides have degree at most two in each coordinate.
    for x, y, z in product((-1, 0, 1), repeat=3):
        a, b, w = readings(u, v, x, y, z)
        drop = u**2 * (F(1, 16) * x**2 + F(33, 1024) * y**2) + v**2 * z**2 * (
            (F(1, 2) + F(7, 32) * y) ** 2 + F(1, 16) * x**2
        )
        assert a - b * w == peak - drop
    # R is positive throughout the cube. On the sphere at least the
    # smallest of the three positive quadratic penalties is paid.
    assert F(16, 25) * (F(33, 64) - F(1, 16) - F(33, 1024)) > F(9, 25) * (
        F(23, 32) ** 2 + F(1, 16)
    )
    assert F(1, 16) > F(33, 1024)
    if v:
        assert min(u**2 * F(33, 1024), v**2 * F(9, 32) ** 2) > 0
    return peak


def calibration(d, u, v, delta):
    points = frame(d)
    n = len(points)
    peak = certificate(u, v)
    total = set()

    def read(i, j):
        mid = tuple(F(x + y, 2) for x, y in zip(points[i], points[j], strict=True))
        return readings(u, v, *mid)

    def run(channel):
        seen = set()

        def scan(i, j):
            assert i <= j and (i, j) not in seen
            seen.add((i, j))
            noise = delta * ((7 * i + 11 * j + 3 * channel) % 9 - 4) / 4
            return read(i, j)[channel] + noise

        factors = recover(n, scan, delta)
        assert len(factors) <= 2 and len(seen) <= 3 * n - 3
        total.update(seen)
        # Entrywise verification certifies every signed expansion at once.
        for i in range(n):
            for j in range(i, n):
                true = (
                    2 * read(i, j)[channel]
                    - (read(i, i)[channel] + read(j, j)[channel]) / 2
                )
                estimated = sum(a[i] * a[j] / t for a, t in factors)
                assert abs(estimated - true) <= 48 * delta
        return factors

    a, b = run(0), run(1)
    assert len(total) <= 5 * n - 10
    # The identity in certificate() gives the exact true maximum here.
    c = [F(1, 2)] * 2 + [F(0)] * (n - 2)
    predicted = predict(a, c) - u**2 * predict(b, c)
    assert abs(predicted - peak) <= 96 * delta
    qa, qb, w = read(0, 1)
    assert qa - w * qb == peak
    return len(total) + 1


def check():
    assert 2 * sum(j**4 for j in (2, 4, 6, 8)) == 11328 < 107**2
    assert F(107, 2) * F(1, 107) == F(1, 2)
    assert F(14143, 10000) ** 2 > 2
    assert 192 * (1 + 2 * F(14143, 10000)) ** 2 < 2820
    for d in (2, 3, 5):
        k = 1 + isqrt(108 * d - 1)
        assert F(d, k**2 - d) <= F(1, 107)
        n = 2 * d**2 - d
        counts = []
        for t in (F(0), F(1, 10**9), F(1, 3)):
            u, v = (1 - t**2) / (1 + t**2), 2 * t / (1 + t**2)
            for delta in (F(0), F(1, 10**7)):
                counts.append(calibration(d, u, v, delta))
        assert max(counts) <= 5 * n - 9
        print(f"d={d}, at most {max(counts)} settings, allowance {5 * n - 9}")
    print("Exact mixed maximum, repeated and nearly equal phases, noisy anchors pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
