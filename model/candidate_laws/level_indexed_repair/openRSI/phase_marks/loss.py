"""Check the signed pairs and conditional loss tests in LOSS.md. No flag data."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
from pathlib import Path
from runpy import run_path


R = run_path(str(Path(__file__).with_name("resets.py")))
F = R["F"]
GAMMA = Q(1, 4)


def pairs():
    data, enclosures = F["T"], F["E"]
    panel = data["load"](data["EX"] / "two_readings.json.gz", data["PANEL"])
    drives = data["load"](enclosures["SKY"] / "drives.json.gz", data["DRIVES"])
    counts = [0, 0]
    for row, drive in zip(panel, drives, strict=True):
        if row[2] != row[3]:
            continue
        w = data["decode"](row, drive[3])
        windows = [
            R["pairs"](w, (40, 23, 10), j, j + 3) for j in range(1, 22, 3)
        ]
        assert windows == [(21,), (48,), (75,), (98,), (117, 125), (148,), (175,)]
        ends = [k for group in windows for k in group]
        assert all(x < y - 3 for x, y in zip(ends, ends[1:]))
        posted = enclosures["read"](w[10])
        signs = [posted[k - 1][0] % 2 - posted[k - 4][0] % 2 for k in ends]
        assert signs == [1, -1, 1, -1, 1, 1, -1, 1]
        counts[int(row[0])] += 1
    assert counts == [72, 72]
    print("Funded at 10, by priority", counts, "eight flips in seven windows")


def circle(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def direct():
    # Survival s and no-flag target probability z². Include r=0 and r=s.
    for s, z in [
        (Q(1, 8), Q(0)),
        (Q(7, 8), Q(7, 8)),
        (Q(25, 36), Q(3, 4)),
        (Q(9, 25), Q(3, 5)),
        (Q(225, 289), Q(15, 17)),
    ]:
        assert 0 <= z * z <= s < 1 and s > 0
        c = (1 - s) / (2 * (1 - z))
        radius = 1 - c
        assert 0 < c < 1
        end = (z - c) / radius
        assert -1 <= end < 1
        assert radius**2 * (1 - end**2) == s - z**2
        assert (end == -1) == (s == z**2)
        integral = radius * (1 - end) / c
        action = 2 * integral / GAMMA
        assert action == 4 * (1 - z) ** 2 / (GAMMA * (1 - s))
        if s == z * z:
            assert action == 4 * (1 - z) / (GAMMA * (1 + z))
        for t in (Q(1, 32), Q(1, 8), Q(1, 2), Q(1), Q(3)):
            a, b = circle(t)
            if a < end:
                continue
            x, y = c + radius * a, radius * b
            assert x * x + y * y == 1 - 2 * c * radius * (1 - a)
            # D is h times the projection onto (b,-a).
            h = radius / (c * b)
            dot = b * x - a * y
            assert dot == c * b and h > 0
            assert (-h * b * dot, h * a * dot) == (-radius * b, radius * a)
            assert h * b**2 == radius * b / c
            assert h * dot**2 == c * radius * b
    # For a noisy target align the orthogonal vector with the remaining
    # no-flag amplitude. Both orientations of that component are possible.
    for t in (Q(1, 10), Q(1, 2), Q(1)):
        u, v = circle(t)
        for a, b in ((Q(1, 2), Q(1, 4)), (Q(0), Q(3, 5)), (u / 2, v / 2)):
            s, z = a * a + b * b, a * u + b * v
            assert s - z * z == (a * v - b * u) ** 2
            c = (1 - s) / (2 * (1 - z))
            radius = 1 - c
            assert radius**2 == (z - c) ** 2 + s - z**2
            assert 2 * (1 - z) / (c * GAMMA) == 4 * (1 - z)**2 / (GAMMA * (1 - s))
    # A rational sample of the replacement cap at a point of radius rho.
    # Use radial velocity -delta² and polar velocity delta.
    for n in (4, 8, 64, 1024):
        delta = Q(1, n)
        a, b = circle(delta)
        for rho in (Q(1), Q(1, 3)):
            x, y = rho * a, rho * b
            dx, dy = -delta**2 * a - delta * y, -delta**2 * b + delta * x
            denominator = -(x * dx + y * dy)
            assert denominator == rho * delta**2 > 0
            assert dx**2 / denominator <= 27 * delta**2
            assert (dx**2 + dy**2) / denominator <= 2


def width():
    # The trace-to-determinant estimate and equality for one loss direction.
    for d in range(2, 6):
        for eig in product((Q(1), Q(7, 8), Q(2, 5), Q(1, 100)), repeat=d):
            survival = sum(eig) / d
            lower = 1 - d * (1 - survival)
            assert prod(eig) >= lower
            assert (prod(eig) == lower) == (sum(x < 1 for x in eig) <= 1)
        # Fixed basis survival 1-1/d, with one squared singular value -> 0.
        for m in (2, 100, 10000):
            eig = (Q(1, m), 1 - Q(1, m)) + (Q(1),) * (d - 2)
            assert sum(eig) == d - 1 and prod(eig) < Q(1, m)

    # For the moving rank-one width extremizer, work in the real basis
    # (u,v). The off-diagonal element is imaginary, of magnitude speed.
    for t in (Q(1, 10), Q(1, 4), Q(1, 3), Q(2, 5)):
        b, a = circle(t)
        q, speed = a * a, a * b
        assert 0 < q <= Q(1, 2) and speed > 0
        assert q * (1 - q) == speed**2
        w_over_pi = 1 / (2 * speed)
        s_over_pi = q * w_over_pi
        assert s_over_pi * (w_over_pi - s_over_pi) == Q(1, 4)


def exponential(x, order):
    return sum(x**k / factorial(k) for k in range(order + 1))


def thresholds():
    # A complete qubit basis with survival >= 0.70 gives exp(-gamma*w) >= 2/5.
    assert 1 - 2 * (1 - Q(7, 10)) == Q(2, 5)
    w = Q(11, 3)
    assert exponential(GAMMA * w, 6) > Q(5, 2)
    basis = Q(8879, 10000)
    assert 0 < basis < w / 2 and basis * (w - basis) < (F["LOW"] / 2) ** 2

    # Constant drive control. The alternating series brackets exp(-pi/4).
    lower = (1 + exponential(-GAMMA * F["HIGH"], 7)) / 2
    upper = (1 + exponential(-GAMMA * F["LOW"], 6)) / 2
    root = Q(15, 17)
    assert Q(7, 10) < lower < upper < root**2
    flag = 4 * (1 - root) / (GAMMA * (1 + root))
    assert flag == 1
    survival_floor = Q(7, 8)
    joint_root = Q(7, 8)
    assert joint_root**2 == Q(49, 64) < survival_floor
    target = 4 * (1 - joint_root) ** 2 / (GAMMA * (1 - survival_floor))
    noisy = 4 * (1 - joint_root - Q(1, 100)) ** 2 / (GAMMA * (1 - survival_floor))
    assert target == 2 and noisy == Q(16928, 10000)

    tangent = Q(2411, 1000)
    near = Q(213, 100)
    assert F["optical"](Q(0)) > tangent and F["optical"](Q(3, 100)) > near
    for price, pilot, tenths, release in (
        (flag, tangent, 328, 7056),
        (target, tangent, 464, 14112),
        (noisy, near, 401, 11944),
        (basis, tangent, 309, 6265),
    ):
        assert 8 * 7 * 8 * pilot * price > Q(tenths, 10) ** 2
        assert 18 * 7**2 * 8 * price >= release
        print("Conditional price", price, "lower tenths of T", tenths, "release", release)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pairs()
    direct()
    width()
    thresholds()
