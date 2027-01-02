"""Read every passive sign and price. Compute the unobserved probabilities exactly."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).with_name("read.py")))
FIT = LAB["FIT"]
COS = FIT["scaled_cosine"]


def quarter(offsets):
    # Probability of the original sign halfway to the second mark.
    # Work in Z[z]/(z^8+1) with z=exp(-i pi/8). Sum squared overlaps
    # with the first two basis vectors. Each squared overlap has denominator 16.
    result = [0] * 8
    for m in (-1, 1):
        for a, b in product(offsets, repeat=2):
            j = (m * (a - b)) % 16
            result[j % 8] += 1 if j < 8 else -1
    # sqrt(2)=z^2-z^6
    assert result == [8, 0, result[2], 0, 0, 0, -result[2], 0]
    assert abs(result[2]) == 4
    return result[2] // 4


def passive(h, r):
    offsets = (-h, -r, r, h)
    levels = [h + F(i, 2) for i in offsets]
    assert min(levels) > 0 and sum(levels) == 4 * h
    assert sorted(t % 8 for t in offsets) == [1, 3, 5, 7]
    # The sign contains the h transition. The unique pair with this
    # difference has nonzero matrix element of the first-two-states projector.
    assert [(b, a) for a, b in product(levels, repeat=2) if b - a == h] == [
        (F(3 * h, 2), F(h, 2))
    ]
    assert h % 2 == 1
    return quarter(offsets)


def bound():
    meter = run_path(str(LAB["R"]["HERE"].parent / "full_screen/measure.py"))
    left, outer, right = meter["PREDICTIONS"]
    lo, hi = F("3.1746") ** 2, F("3.1749") ** 2
    # At the endpoints test the projected Gram residual in the sum/difference basis.
    plus = left[0] + right[0] - outer[1] / 2 - lo / 20
    minus = outer[0] / 2 - lo / 12
    cross = (right[1] - left[0]) / 2
    assert right[0] > left[1] and min(plus, minus) > 0 and plus * minus > cross**2
    assert outer[1] / 2 - hi / 12 < 0
    print("3.1746 < cT < 3.1749 on the limiting ruler for 3,5,7")


def check():
    assert passive(3, 1) == 1 and passive(7, 3) == -1
    assert (passive(5, 1), passive(5, 7)) == (-1, 1)
    # A new detector model. Keep both bills and the sampled signs.
    table = run_path(str(LAB["JOBS"]))["check"]()
    contacts = FIT["LAB"]
    marks = 0
    for scan in (0, 1):
        states = set()
        patterns = set()
        for letters in product("fo", repeat=3):
            key = "".join(letters)
            _, pages, _ = LAB["W"]["archive"][f"202/{scan}"][key]
            words = [contacts["contacts"](pages, *r) for r in contacts["READERS"]]
            assert all(len(w) == 12 for w in words)
            mid = words[1][0]
            x, y = [int(w[0] != mid) for w in words[::2]]
            long, short, _ = map(sum, zip(*table[key], strict=True))
            h = 3 + 2 * (long - 66)
            assert h == 3 + 2 * (short - 8) == 3 + 2 * (x + y)
            assert h * h == 9 + 16 * (x + y) + 8 * x * y
            for j in range(4):
                states.add((x, y, (j + int(mid < 0) * 2) % 4))
                patterns.add(tuple(tuple(w[j : j + 4]) for w in words))
            for i in range(12):
                center = mid * (1 if i % 4 < 2 else -1)
                assert center == mid * COS(h * (1 - 2 * i)) * COS(h)
                assert [w[i] for w in words] == [
                    (-1) ** x * center,
                    center,
                    (-1) ** y * center,
                ]
                marks += 3
        assert len(states) == len(patterns) == 16
    assert marks == 576
    print(marks, "signed samples, 16 distinct future reports per scan")
    print("One disagreement, probability of initial sign at T/4: (2 +/- sqrt(2))/4")
    bound()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
