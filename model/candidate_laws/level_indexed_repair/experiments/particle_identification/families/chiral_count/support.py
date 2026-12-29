"""Replay the science receipts and score two independent electric support tests."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parents[3] / "openwave/charge/three_arm/read.py"))


def received():
    THREE["inventory"]()
    load = THREE["load"]
    data = load(THREE["HERE"] / "books.json.gz")
    original, _ = THREE["READ"]["calibrate"](load(THREE["CHARGE"] / "books.json.gz"))
    stops = data["stops"]
    low = {u: (-1 if r == 2 else r) for u, r in original.items()}
    high = low | dict(zip(stops, (2, -3, 1), strict=True))
    assert tuple(low.get(u, 0) for u in stops) == (-1, 0, 1)
    visited = 0
    for arm in data["archive"].values():
        roster = arm["roster"]
        for case in arm["shots"].values():
            # Per local science event, compare the two integer lifts of the
            # transfer terms in the calibrated stock-plus-door inventory.
            for stage in case["stages"]:
                for u in stage["grants"]:
                    assert (low.get(u, 0) - high.get(u, 0)) % 3 == 0
                for name, raw in stage["books"].items():
                    u = int(name)
                    for word in bytes.fromhex(raw):
                        k = word & 7
                        v = roster[name][0][k] if k < 3 else u
                        sign = -1 if k < 3 else 1
                        assert (sign * (low.get(v, 0) - high.get(v, 0))) % 3 == 0
                        visited += 1
    return visited


def fixed(q):
    """cos(q theta) by the integer recurrence at cos(theta)=3/5."""
    n = abs(q)
    a, b = 1, 3
    for _ in range(n):
        a, b = b, 6 * b - 25 * a
    assert n == 0 or a % 5 == 3
    c = F(a, 5**n)
    return (1 - c) * (5 * c - 3) ** 2 / 128


def convolution(a, b):
    result = Counter()
    for i, x in a.items():
        for j, y in b.items():
            result[i + j] += x * y
    return result


def randomized(q, grid=None):
    """Flux average via exact Fourier coefficients; integer-grid alias control."""

    def cosine(k):
        result = Counter()
        result[k] += F(1, 2)
        result[-k] += F(1, 2)
        return result

    c, general = cosine(1), cosine(q)
    difference = general.copy()
    difference.subtract(c)
    first = Counter({0: F(1)})
    first.subtract(general)
    coeff = convolution(first, convolution(difference, difference))
    if grid is None:
        return coeff[0] / 8
    return sum(val for k, val in coeff.items() if k % grid == 0) / 8


def main():
    events = received()
    normal, exotic = (-1, 0, 1), (2, -3, 1)
    assert sum(exotic) == sum(normal) == 0 and sum(q * q for q in exotic) == 14
    assert [fixed(q) for q in normal] == [0, 0, 0]
    assert [fixed(q) for q in exotic] == [F(121, 625), F(69696, 78125), 0]
    assert sum(map(fixed, exotic)) / 3 == F(84821, 234375)
    assert F(4, 10**6) < fixed(61) < F(5, 10**6)
    for q in range(-70, 71):
        expected = 0 if abs(q) <= 1 else F(3, 32) if abs(q) == 2 else F(1, 8)
        assert randomized(q) == expected and randomized(q, 211) == expected
    assert randomized(211, 211) == 0 and randomized(212, 211) == 0
    assert sum(map(randomized, exotic)) / 3 == F(7, 96)
    print(
        f"{events} native local science entries agree modulo three under both integer lifts."
    )
    print("Fixed flux, equal exposures: 0 vs 84821/234375. Random flux: 0 vs 7/96.")
    print(
        "Uniform-flux dark probabilities by |q|: 0 at 0,1; 3/32 at 2; 1/8 at every larger integer."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
