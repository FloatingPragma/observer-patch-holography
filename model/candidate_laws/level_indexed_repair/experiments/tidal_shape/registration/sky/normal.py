"""Check a normal release test with exactly the same prompt planar links."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parents[3] / "openRSI/clock/returns/priority.py"))


def survey():
    # Coordinates in units of (1, sqrt(3))/10000.
    xy = {
        8: (2, 0),
        21: (1, 1),
        38: (-1, 1),
        23: (-2, 0),
        10: (-1, -1),
        3: (1, -1),
        19: (4, 0),
        40: (-4, 0),
    }
    assert len(set(xy.values())) == len(xy) == 8
    for u, v in P["LINKS"]:
        x, y = xy[u]
        a, b = xy[v]
        assert (x - a) ** 2 + 3 * (y - b) ** 2 == 4
    # |kz| <= 1/4. cosh x <= 1+x² by the geometric series on the tail.
    t = Q(1, 16)
    assert 1 / (2 * (1 - t)) <= 1
    assert (1 + t) / (1 - t / 2) <= 1 + 2 * t
    assert (1 + t) < 2
    assert Q(1, 5000) < Q(1, 8) < Q(1, 2)
    assert Q(1, 4) / (1 - t / 2) < Q(1, 3)


def source():
    # Einstein contractions in a static orthonormal frame at one point.
    # Identity on the coefficient basis of (-a''/a, N''/N, H², H N'/N, Lambda).
    for i in range(5):
        a, n, h, g, lam = [int(i == j) for j in range(5)]
        rho = 2 * a - h - lam
        parallel = n - a + g + lam
        normal = 2 * g + h + lam
        assert Q(rho + 2 * parallel - normal, 2) + h == n
        assert Q(-rho - lam - 3 * h, 2) == -a - h
    # Exact example at k=1, L=1/5. Bound sec and tan with alternating terms.
    c = Q(14, 15)
    L = Q(1, 5)
    assert c**2 < 1 - Q(1, 9)

    def bounds(x):
        cos_lo = 1 - x**2 / 2
        cos_hi = cos_lo + x**4 / 24
        return (
            1 / cos_hi,
            1 / cos_lo,
            (x - x**3 / 6) / cos_hi,
            (x - x**3 / 6 + x**5 / 120) / cos_lo,
        )

    low, _, turn, _ = bounds(c * L)
    assert low > Q(1017, 1000) and c * turn > Q(176, 1000)
    lo, hi, turn, top = bounds(L)
    assert Q(1020, 1000) < lo < hi < Q(1021, 1000)
    assert Q(202, 1000) < turn < top < Q(203, 1000)
    assert L < Q(1, 4) / (1 + Q(1, 16))
    print("Clock ratio above 1.017, initial inward radar acceleration above 0.176")


def electric():
    # Total Maxwell components, including a normal ray and cancelling amplitudes.
    for E, M in [
        ((1, 0, 0), (0, 1, 0)),
        ((2, -1, 3), (-2, 5, 7)),
        ((0, 0, 0), (0, 0, 0)),
    ]:
        rho = Q(sum(t * t for t in E + M), 2)
        px, py, pz = [rho - e * e - m * m for e, m in zip(E, M, strict=True)]
        assert (rho + px + py - pz) / 2 == E[2] ** 2 + M[2] ** 2
        if E == (1, 0, 0):
            assert rho == pz == 1 and px == py == 0
    assert 1 / (4 * (1 - Q(1, 32)) ** 4) < 1 - Q(1, 9)
    s, L = Q(1, 10), Q(1, 5)
    J = s / 2
    assert J**2 / s == Q(1, 40)
    assert (L - s) * J**2 / s == Q(1, 400)


def check(replay=False):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if replay:
        P["check"]()
    survey()
    source()
    electric()


if __name__ == "__main__":
    check(replay=True)
