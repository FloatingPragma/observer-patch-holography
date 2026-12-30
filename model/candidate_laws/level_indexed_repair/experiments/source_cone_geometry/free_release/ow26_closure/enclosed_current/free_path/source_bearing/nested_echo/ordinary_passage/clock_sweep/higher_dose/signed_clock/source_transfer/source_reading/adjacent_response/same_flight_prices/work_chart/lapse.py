"""Bound optical distortion for the signed q97 chain and its two absent comparisons."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHART = run_path(str(HERE / "glued.py"))


def bounds(squares):
    def distance(u, v):
        return CHART["sqrt_bounds"](squares[tuple(sorted((u, v)))])
    a, b = distance(5, 16), distance(7, 16)
    c, d = distance(5, 12), distance(12, 16)
    lower = a[0] + 2 * b[0]
    upper = c[1] + d[1]
    assert lower > upper > 0
    return lower / upper, (lower-upper) / (lower+upper), (lower-upper) / 5


def main():
    thresholds = {6: (13376, 1444, 1416), 12: (13557, 1510, 1385), 24: (14112, 1705, 1552)}
    for bid, squares in CHART["measurements"]():
        results = bounds(squares)
        assert all(x > Q(t, 10000) for x,t in zip(results, thresholds[bid], strict=True))
        print(bid, "lower bounds on lapse ratio, relative distortion and absolute distortion",
              *(float(x) for x in results))
        def distance(u, v):
            return CHART["sqrt_bounds"](squares[tuple(sorted((u, v)))])
        lower = 2 * distance(5, 12)[0] + distance(5, 25)[0]
        upper = distance(5, 16)[1] + distance(16, 25)[1]
        floor = {6: Q(11817,10000), 12: Q(12055,10000), 24: Q(11419,10000)}[bid]
        assert lower > floor * upper
        print("required ratio using earned receipts alone exceeds", float(floor))



if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
