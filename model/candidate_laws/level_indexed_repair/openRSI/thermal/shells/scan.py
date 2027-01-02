"""Sharp coasting thresholds across nested receipt comparisons. See SCAN.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent
FR = run_path(str(HERE / "fronts.py"))
COAST = run_path(str(HERE / "coast.py"))
h = COAST["h"]
gamma_squared = COAST["gamma_squared"]
peak = COAST["peak"]
Q = F(15, 11)


def recorded():
    priorities = []
    reference = None
    for key, *rows in FR["read"]():
        if key[3]:
            continue
        priority = key[0]
        assert key == [priority, 0, 0, 0, 113, 118]
        priorities.append(priority)
        counts = []
        for j, (params, start, (words, marks), *_) in enumerate(rows):
            assert params == [3, 104 * j, 10, 1040 - 104 * j]
            f = FR["clip"](marks, start)
            FR["audit"](words, priority, f)
            h = FR["H"]
            sources, _ = h["observe"](priority, words)
            assert sources == [104 * j, 1040 - 104 * j, 0, 0]
            n = {
                i: h["incoming"]({i: bytes.fromhex(w)}, priority, i).total()
                for i, w in zip(h["D"], words, strict=True)
            }
            assert (n[19], n[40]) == tuple(map(len, f))
            for i, a, b in [
                (19, 24, 0),
                (8, 72, 0),
                (21, 27, 9),
                (10, 55, 21),
                (3, 21, 55),
                (38, 9, 27),
                (23, 0, 72),
                (40, 0, 24),
            ]:
                assert 24 * n[i] == a * n[19] + b * n[40]
            if j == 3:
                assert (n[21], n[38]) == (216, 252)
                early = F(n[38], n[21])
            if j == 7:
                assert (n[21], n[38]) == (252, 216)
                assert early / F(n[38], n[21]) == F(7, 6) ** 2
            counts.append(tuple(map(len, f)))
        assert counts == [(96 + 12 * j, 216 - 12 * j) for j in range(11)]
        if reference is None:
            reference = counts
        assert reference == counts
    assert priorities == [False, True]
    return reference


def ratio_certificate(counts, edge):
    # Outward order goes from the inner to the outer station.
    p = F(18 - edge, 8 + edge)
    for inner in [0, 1]:
        ratios = [F(row[1 - inner], row[inner]) for row in counts]
        if inner:
            ratios.reverse()
        assert ratios[3] == Q and ratios[7] == 1 / Q
        assert ratios[edge] == p and ratios[10 - edge] == 1 / p
        assert all(a > b for a, b in zip(ratios, ratios[1:]))
        assert ratios[edge] / ratios[3] == ratios[7] / ratios[10 - edge]
    return p


def H(u):
    return (3 * u - u**3) / 2


def t_bounds(u, ell):
    cube = (ell - 1) * H(u) / (ell - H(u))
    low, high = F(0), F(1)
    for _ in range(64):
        mid = (low + high) / 2
        if mid**3 < cube:
            low = mid
        else:
            high = mid
    assert low**3 < cube <= high**3
    return low, high


def minimum(p, expected):
    ell = p * Q
    d = p / Q
    assert d >= 1 and ell > F(3, 2)
    lo, hi = F(45, 100), F(1, 2)
    assert COAST["slope"](hi) > 0 > COAST["slope"](F(3, 4))
    assert F(3, 4) < t_bounds(lo, ell)[0]
    assert h(lo) < h(t_bounds(lo, ell)[1])
    assert h(hi) > h(t_bounds(hi, ell)[0])
    for _ in range(46):
        mid = (lo + hi) / 2
        tl, th = t_bounds(mid, ell)
        if h(mid) < h(th):
            lo = mid
        else:
            assert h(mid) > h(tl)
            hi = mid
    # The expression peak in COAST uses its original L as a prefactor.
    low = peak(lo, t_bounds(hi, ell)[1]) * ell / COAST["L"]
    high = peak(hi, t_bounds(lo, ell)[0]) * ell / COAST["L"]
    assert gamma_squared(expected) < low < high < ell
    assert high < gamma_squared(expected + F(1, 10**12))

    # At the optimizing geometry, the inward crossing also succeeds.
    # Its normalized maximum is at most 1+(1/3-x)/(2/3-b*u).
    bu = F(2, 3) * (d - 1) * H(hi) / (d - H(hi))
    assert 0 <= bu < F(2, 3)
    assert 1 + (1 - lo**2) / (2 - 3 * bu) < low
    return low, high


def check():
    counts = recorded()
    for edge, digits in enumerate(
        [765273444856, 713786876740, 652327726577, 577160056828]
    ):
        p = ratio_certificate(counts, edge)
        low, high = minimum(p, F(digits, 10**12))
        if edge == 3:
            assert high < gamma_squared(F(3, 5))
        else:
            assert gamma_squared(F(3, 5)) < low
        assert high < gamma_squared(F(4, 5))
        print(
            104 * edge,
            104 * (10 - edge),
            "speed infimum in",
            (digits, digits + 1),
            "/ 10^12",
        )

    # The all-purchase radial and angular comparisons at speed 4/5.
    g = gamma_squared(F(4, 5))
    p = F(9, 4)
    minimum_endpoint = Q**2 / g
    b = Q * p / g
    assert b == F(243, 220) and minimum_endpoint == F(81, 121)
    z = minimum_endpoint / g
    curvature = z * (b - 1) ** 2 / (b**2 + b + 1)
    assert curvature == F(385641, 486749725)
    assert (curvature * z / 12) ** 2 > F(24, 10**6) ** 2 * (1 - z) ** 3
    assert FR["log_lower"](Q) / 2 + curvature / 2 > F(155, 1000)
    assert (g - 1) / (g / Q - 1) == F(12, 7)
    assert F(77, 100) ** 2 * F(12, 7) > 1
    print("Conditional timing, release and bearing checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
