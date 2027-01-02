"""Compare actual paid totals and binary signs to the admissible frequency bands."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "read.py"))
REF = run_path(str(HERE / "reference/read.py"))
SOURCE = run_path(str(HERE.parent.parent / "fit.py"))["LAB"]


def prices():
    load = run_path(str(HERE.parent / "read.py"))["load"]
    tests = load("extended/orders", CHECK["ORDERS_HASH"])
    controls = load("extended/reference/references", REF["HASH"])
    bill = {}

    def grants(sample):
        return sum(g for _, g, _ in sample[0])

    for level, scan, key, k, arm, samples in tests:
        bill[level, scan, key, k, arm] = grants(samples[1])
    for level, scan, key, _, marks in controls:
        for k, (_, arms) in enumerate(marks, 1):
            for arm, sample in enumerate(arms):
                bill[level, scan, key, k, arm] = grants(sample)
    raw = CHECK["Q"]["load"]()
    costs = {}
    for level, scan in product((202, 5), (0, 1)):
        for letters in [*product("fo", repeat=3), "---", "bbb"]:
            t = "".join(letters)
            i = (t[0] != t[1]) + (t[1] != t[2]) if t[0] in "fo" else t
            for k in range(1, 6 if level == 202 else 4):
                total = sum(
                    bill[level, scan, t, n, a] for n, a in product((k, k + 1), range(2))
                )
                assert costs.setdefault(i, total) == total
            if level == 202 and type(i) is int:
                _, books, _ = raw[f"202/{scan}"][t]
                signs = SOURCE["contacts"](books, *SOURCE["READERS"][1])
                assert len(signs) == 12 and all(
                    s == signs[0] * (-1) ** (j // 2) for j, s in enumerate(signs)
                )
    assert costs == {0: 66, 1: 67, 2: 68, "---": 68, "bbb": 68}
    print("Grant totals", costs)


def fits(h, H, n):
    delta = h - H
    sign = 1 if H % 4 == 1 else -1
    phases = [
        j * delta + s * (sign + delta) / 2 for j, s in product(range(n), range(2))
    ]
    return max(phases) - min(phases) < 1


def bands(n):
    limit = 2 * n - 3
    assert F(4, limit) < 2
    for z in range(1, limit):
        assert F(z + 1, limit) <= 1
    # At the next integer the admissible interval opens, and remains open
    # because z*(1+1/(2n-1)) - (z+2)*(1-1/limit) then strictly increases.
    z = limit
    low, high = (1 - F(1, limit)) / z, (1 + F(1, limit + 2)) / (z + 2)
    assert low < high
    h = [(z + i) * (low + high) / 2 for i in range(3)]
    assert all(fits(f, 1, n) for f in h)
    assert all(fits(8 * (F(1, 8) + i), 1 + 8 * i, n) for i in range(3))
    print(
        n,
        "primary and intervening marks. Smallest positive integer excess",
        z,
        "witness",
        h,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    prices()
    bands(6)
