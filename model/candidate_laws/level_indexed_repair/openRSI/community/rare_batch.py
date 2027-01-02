"""Finite test with two independent hidden permutations. See BATCH.md."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from runpy import run_path

LIMIT = run_path(str(Path(__file__).with_name("rare_limit.py")))
EPS = F(1, 2000)
N = 36000000
BITS = list(product((0, 1), repeat=3))
SIGNS = list(product((1, -1), repeat=3))


def widths():
    # Freeze the two-entry answer lists at each wing.
    for lists in product(tuple(product((1, -1), repeat=2)), repeat=3):
        h, y = {}, {}
        for x in BITS:
            signs = tuple(lists[i][x[i]] for i in range(3))
            h[x] = prod(signs) * (-1) ** sum(x)
            y[x] = {0: 1, 1: -1}.get(signs.count(1), 0)
        assert abs(sum(h.values())) == 8 * int(all(a != b for a, b in lists))
        assert sum(y.values()) <= 8 * int(all(a == b == -1 for a, b in lists))
        for table, bound in [(h, 4), (y, F(17, 4))]:
            for x in BITS:
                total = 0
                for i in range(3):
                    diff = sum(
                        table[prefix + (0,) + x[i + 1 :]]
                        - table[prefix + (1,) + x[i + 1 :]]
                        for prefix in product((0, 1), repeat=i)
                    )
                    total += F(diff, 2**i) ** 2
                assert total <= bound


def intersections():
    # The inverse image of a fixed subset under a random permutation is uniform.
    for n in range(1, 6):
        subsets = [list(map(set, combinations(range(n), m))) for m in range(n + 1)]
        for a, b, c in product(range(n + 1), repeat=3):
            sizes = [
                len(set(range(a)) & u & v) for u, v in product(subsets[b], subsets[c])
            ]
            for j in range(n + 1):
                exact = F(sum(comb(k, j) for k in sizes), len(sizes))
                assert exact == F(prod(comb(m, j) for m in (a, b, c)), comb(n, j) ** 2)
                assert exact <= comb(n, j) * F(a * b * c, n**3) ** j


def upper_sqrt(x):
    return LIMIT["root"](x, 2)[1]


def check():
    widths()
    intersections()
    assert 2 * N * EPS**2 == 18
    alpha, h, d, v, eta = F(20, 53), F(1, 5), F(1, 5), F(112, 265), F(7, 20)
    c, s = F(45, 53), F(28, 53)
    assert (
        c * c + s * s == 1
        and 1 - 2 * alpha * d == c
        and 4 * d * (1 - d) * s * s == v * v
    )
    assert 8 * eta**2 < 1 and h * h <= alpha**3
    _, _, low, high, q, flip, verify = LIMIT["brackets"](3, alpha, h, d, v)
    assert F(31037497, 10**8) < low < high < F(31037498, 10**8) < eta
    LIMIT["response"](3, alpha, h, d, v, F(3, 10), q, flip, verify)
    cut_h, cut_y, cut_m, cut_u, cut_w = map(
        F, ("0.02054", "0.00155", "0.50843", "0.348", "0.00275")
    )
    a, b = F("0.2685"), F("0.1122")
    for mean, width, support, goal in [(cut_h, 12, cut_u, a), (cut_y, 13, cut_w, b)]:
        # The first square root may exceed two.
        penalty = 3 * upper_sqrt(width * support / 9) * EPS
        assert mean - penalty > (upper_sqrt(goal**3) + EPS) ** 2
    assert a + 2 * b > 1 - cut_m + 2 * EPS
    z = alpha * d
    w = eta * (1 - h * h) * d**3
    u = eta - w
    m = (1 - 2 * d) * c
    H = eta * F(4, 5) * v**3
    Y = w * (1 - z) ** 2 * (1 - 4 * z)
    assert w == F("0.002688") and m == F(27, 53)
    assert m - 2 * EPS >= cut_m
    for support, limit, mean, threshold in [(u, cut_u, H, cut_h), (w, cut_w, Y, cut_y)]:
        for size, gap in ((1, limit - support), (2, mean - threshold)):
            error = 2 * EPS * upper_sqrt(support) + F(4, 3) * size * EPS**2
            assert 0 < error <= gap
            assert N * error**2 >= 36 * (support + size * error / 3)
    print(
        "Five rejection thresholds, seven classical bounds and five ideal tails passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
