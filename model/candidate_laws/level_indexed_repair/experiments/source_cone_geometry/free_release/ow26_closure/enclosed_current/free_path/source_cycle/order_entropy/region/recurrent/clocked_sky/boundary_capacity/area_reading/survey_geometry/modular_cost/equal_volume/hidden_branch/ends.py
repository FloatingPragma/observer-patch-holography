"""Certify the two possible splits, period counts and sharp entropy gap."""

from fractions import Fraction as F
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
LEAF = ()
FORK = (LEAF, LEAF)
CHAIN = ((LEAF,),)
SPLITS = {"A": (LEAF, FORK), "B": (CHAIN, CHAIN)}


def price(tree):
    return 1 / (F(3) - sum(map(price, tree)))


def turns(tree, inputs):
    # A whole-turn solution, checked down to every terminal.
    t = price(tree) * inputs
    assert t.denominator == 1
    replies = [turns(child, int(t)) for child in tree]
    assert 3 * t == inputs + sum(replies)
    return int(t)


def split():
    target = 3 - 1 / F(21, 47)
    assert target == F(16, 21)
    assert target - F(1, 3) == F(3, 7)
    other = target - F(3, 8)
    assert other == F(65, 168) and other < F(3, 7)
    assert F(2, 5) < 3 - 1 / other < F(3, 7)
    assert target == 2 * price(CHAIN)
    for pair in SPLITS.values():
        assert price(pair) == F(21, 47)


def table(left, right):
    # right is the shape below 128.
    b33, b65 = (LEAF,), (right,)
    assert (price(b33), price(b65)) == (F(3, 8), F(47, 120))
    assert turns((b33, b65), 268) == 120
    counts = (120, 120 - turns(b33, 120), 120 - turns(b65, 120))
    assert counts == (120, 75, 73)
    assert turns(left, 47) == 21
    misses = [21 - turns(child, 21) for child in left]
    assert gcd(21, 268) == 1 and sum(misses) == 26
    rows = [(0, counts[1] * 21, counts[2] * 21)]
    rows.extend(tuple(m * c for c in counts) for m in misses)
    assert sum(map(sum, rows)) == R["Q"]
    return tuple(rows)


def check():
    split()
    measured = R["check"]()
    for key, left in SPLITS.items():
        for right in SPLITS.values():
            assert table(left, right) == measured[key]
    # The two rows split 14:12 vs 13:13. Use the positive series
    # for the binary entropy deficit with a geometric tail.
    mass = F(26 * 268, R["Q"])
    z = F(1, 13)
    partial = sum(z ** (2 * j) / (2 * j * (2 * j - 1)) for j in range(1, 9))
    high = partial + z**18 / (18 * 17 * (1 - z * z))
    assert F(2048011477, 10**12) < mass * partial < mass * high < F(2048011478, 10**12)
    print("Gap in nats between 0.002048011477 and 0.002048011478")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
