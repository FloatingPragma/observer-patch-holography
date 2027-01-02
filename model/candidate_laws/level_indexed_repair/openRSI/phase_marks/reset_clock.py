"""Local response under replacement of the exterior. Synthetic controls, recorded endpoints."""

from fractions import Fraction as Q
from math import pi, sin, cos
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent
QUIET = run_path(str(HERE / "quiet_cut.py"))
FALL = run_path(str(HERE / "fall.py"))


def phase():
    # P selects the destination, the first component. Test both signs of coherence.
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            for theta in (pi / 4, pi / 2, pi):
                z = complex(a, b)
                extracted = 2 * (a - (z * complex(cos(theta), sin(theta))).real)
                rotated = 2 * (z * complex(cos(theta / 2), sin(theta / 2))).imag
                assert abs(extracted - 2 * sin(theta / 2) * rotated) < 1e-12


def echo():
    # In the active model the angular rate is unchanged. For a remote
    # control eigenstate the same generator reverses in the second half.
    for i in range(65):
        s = Q(i, 64)
        a, b = (float(s) * pi / 2, float(1 - s) * pi / 4)
        p = sin(a) ** 2
        assert abs(sin(a + b + b) ** 2 - 1) < 1e-12
        assert abs(sin(a + b - b) ** 2 - p) < 1e-12
        assert abs(p + cos(a) ** 2 - 1) < 1e-12


def check():
    gaps = QUIET["main"]()
    n = len(gaps)
    assert n == 10
    phase()
    echo()
    # Prove the constants used in the cosine bound and the example.
    x = Q(9, 10)
    assert x - x**3 / 6 > Q(3, 4)
    assert FALL["LOW"] > Q(314, 100)
    margin = Q(3, 4) * (Q(314, 100) - x) - 1
    assert margin > 0 and margin**2 > Q(7, 16)
    price = Q(39, 100)
    assert 0 < 1 - Q(3, 4) * price and (1 - Q(3, 4) * price) ** 2 > Q(1, 2)
    assert 18 * 49 * n * price > 3439
    assert 8 * 7 * n * price * FALL["optical"](0) > Q(229, 10) ** 2
    print("Synthetic response, conditional action per gap above", price)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
