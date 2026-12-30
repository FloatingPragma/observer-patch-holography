"""Check which side of the two control legs can contain the source on a flat chart."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def normal_block(g):
    # Gram of YX, YO, YF, YC. Multiply the normal-plane Gram by det(base).
    a, b = g[0][:2]
    d = g[1][1]
    det = a * d - b * b
    assert a > 0 and det > 0

    def projected(i, j):
        u, v = g[i][:2]
        s, t = g[j][:2]
        return det * g[i][j] - d * u * s + b * (u * t + v * s) - a * v * t

    return projected(2, 2), projected(2, 3), projected(3, 3)


def boundary(edges, side):
    # To put F and C on the same side a positive combination of F_perp and
    # -C_perp must vanish. For opposite sides use F_perp and +C_perp.
    def corner(bps):
        factors = ((10000 - bps) ** 2, (10000 + bps) ** 2)
        for signs in product((0, 1), repeat=10):
            nums = [x * factors[j] for x, j in zip(edges, signs, strict=True)]
            f, t, c = normal_block(R["gram"](nums, 5))
            assert min(f, c) > 0
            if side * t > 0 and t * t >= f * c:
                return signs
        return None

    lo, hi = 0, 1000
    if corner(hi) is None:
        return hi, None, None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if corner(mid) is None:
            lo = mid
        else:
            hi = mid
    return lo, hi, corner(hi)


def main():
    cache = {}
    for (width, x, n), (homes, squared, _) in R["surveys"]().items():
        if width != 18:
            continue
        five = tuple(int(3 * n * v) for v in R["first_five"](squared, len(homes)))
        if five not in cache:
            cache[five] = [boundary(five, sgn)[:2] for sgn in (1, -1)]
        same, other = cache[five]
        assert same[1] is not None
        assert (other[1] is None) == (x != 12)
        print(
            x, n, "first feasible same side, opposite side (basis points)", cache[five]
        )
    return cache


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
