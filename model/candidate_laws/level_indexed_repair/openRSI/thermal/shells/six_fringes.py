"""The six reserved contrasts, computed from the observed counts. See SIX_FRINGES.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GRANTS = [
    [84, 636, 21, 299],
    [196, 444, 49, 351],
    [280, 280, 84, 396],
    [240, 240, 150, 410],
    [108, 372, 27, 533],
    [200, 200, 60, 580],
    [160, 160, 126, 594],
]
L = (108, 132, 156, 180)
R = 300
N = tuple(k // 3 for k in L)
M = R // 3


def ranges(i, d):
    return ((N[i] - d) / (M + d)) ** 2, ((N[i] + d) / (M - d)) ** 2


def line(d):
    a = ranges(0, d)[0]
    b = ranges(3, d)[0]
    return tuple(((3 - i) * a + i * b) / 3 for i in range(4))


def residual(d):
    return 3 * (line(d)[1] - ranges(1, d)[1])


def bounds():
    assert N == (36, 44, 52, 60) and M == 100
    lo, hi = Q(49998437, 10**8), Q(49998438, 10**8)
    assert residual(lo) > 0 > residual(hi)
    assert residual(Q(49, 100)) > Q(7, 10000)
    for d, cap in ((lo, Q(242, 10**11)), (Q(49, 100), Q(1, 1000))):
        assert (Q(22, 7) * (Q(1, 2) - d)) ** 2 < cap
    # Line at the root passes through the other two allowed intervals.
    assert ranges(2, lo)[0] < line(hi)[2] <= line(lo)[2] < ranges(2, lo)[1]
    for i in (1, 2):
        assert ranges(i, hi)[0] <= line(hi)[i] <= ranges(i, hi)[1]
    # Positive shifted responses over the full four-station menu.
    for d in (lo, hi):
        y = line(d)
        off = (L[3] - L[0]) * y[0] / (y[3] - y[0]) - L[0]
        assert -69 < off < -68
        assert all(
            h / y[0] == (n + off) / (L[0] + off) for n, h in zip(L, y, strict=True)
        )
    # Three rational squares really can occur. The fourth misses.
    s = 61**2 - 49**2
    assert s == 71**2 - 61**2 and 24 * Q(49**2, s) - 108 > -72
    assert 79**2 < 71**2 + s < 80**2


def check():
    bounds()
    for rev, pairs, grants, _ in run_path(str(HERE / "separate.py"))["panels"]():
        p = [(x, R) for x in L] + [(x, R + 72) for x in L[:-1]]
        assert [grants[k] for k in p] == GRANTS
        c = [pairs[k][0] for k in p]
        assert c[:4] == [234, 261, 288, 315] and c[4:] == c[1:4]
        assert all(x % 3 == y % 3 == 0 for x, y in p)
        print(
            "Reversed",
            rev,
            "three equalities at 21. Required deviation exceeds 0.49998437 turns.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
