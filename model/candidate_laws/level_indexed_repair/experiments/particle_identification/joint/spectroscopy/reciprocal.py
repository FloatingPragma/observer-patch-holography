"""Exact three-transition recoil control in arbitrary energy and frequency units."""

from fractions import Fraction as F


def two_lines(upper, lower, action):
    difference = upper**2 - lower**2
    return difference / (2 * upper * action), difference / (2 * lower * action)


def reconstruct(emitted, absorbed):
    assert 0 < emitted < absorbed
    gap = 2 * emitted * absorbed / (emitted + absorbed)
    ratio = absorbed / emitted
    lower = gap / (ratio - 1)
    return lower, lower * ratio


def predict_third(first, second):
    low, middle = reconstruct(*first)
    check_middle, high = reconstruct(*second)
    if middle != check_middle:
        return None
    return two_lines(high, low, F(1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    first = F(9, 5), F(9, 4)
    second = F(24, 7), F(24, 5)
    held = F(33, 7), F(33, 4)
    assert predict_third(first, second) == held
    assert first[0] + second[0] != held[0]
    assert predict_third(first, (second[0], second[1] + 1)) is None
    for action in (F(1), F(7, 13)):
        pairs = [
            two_lines(F(high), F(low), action)
            for high, low in ((10, 8), (14, 10), (14, 8))
        ]
        assert predict_third(*pairs[:2]) == pairs[2]
    print("Rest-recoil control predicts third emission 33/7 and absorption 33/4.")
