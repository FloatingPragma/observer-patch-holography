"""All changes of deterministic registers preserving B conditional on U and W."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE.parent / "discrimination.py"))
D = F(3, 55)


def change(index, da, dc):
    """Return rational bounds in nats from log 2 and log 3."""
    n, j, k, z = index
    two = 2 * (da + dc) - F(2 * j, 3) * da + k * dc - F(5 * z, 3) * (da + dc)
    three = -2 * (da + dc) + n * da
    return H["linear"]((D * two, H["B"]), (D * three, H["LOG3"]))


def partition_counts():
    # To retain a nontrivial three-way split, choose a bijective partition
    # or one of three ways of singling out just one item.
    counts = Counter()
    for parts in product(range(5), repeat=5):
        n = sum(p > 0 for p in parts)
        j = sum(p in (1, 2, 3) for p in parts)
        for binary in product(range(2), repeat=8):
            counts[n, j, sum(binary[:5]), sum(binary[5:])] += 1
    assert counts.total() == 5**5 * 2**8 and len(counts) == 504
    return counts


def main():
    shapes = run_path(str(HERE / "read.py"))["main"]()
    a, c, _ = shapes.pop("base")
    survivors = Counter()
    worst, slopes = [], []
    indices = partition_counts()
    for index in indices:
        slope = change(index, F(1), -F(7, 8))
        assert slope[0] * slope[1] > 0
        slopes.append((min(map(abs, slope)), max(map(abs, slope)), index))
        values = {k: change(index, x - a, y - c) for k, (x, y, _) in shapes.items()}
        for lo, hi in values.values():
            assert (lo == hi == 0) or lo * hi > 0
        best = max(t[0] for t in values.values())
        assert best > 0
        worst.append((best, max(t[1] for t in values.values()), index))
        if max(values[k][1] for k in ("four", "nine", "interior")) <= 0:
            lifts = [k for k in ("larger", "smaller") if values[k][0] > 0]
            assert len(lifts) == 1
            survivors[lifts[0]] += 1
    assert survivors == {"smaller": 3, "larger": 12}
    for label, results in (("slope", slopes), ("lift", worst)):
        lo, hi, index = min(results)
        assert hi == min(v[1] for v in results)
        if label == "slope":
            assert F(".000618279") < lo <= hi < F(".000618280") and index == (
                3,
                3,
                3,
                0,
            )
        else:
            assert F(".000000950467") < lo <= hi < F(".000000950468") and index == (
                2,
                1,
                2,
                3,
            )
        print(label, index, float(lo), float(hi))
    print("504 coefficient choices. Fifteen survivors:", dict(survivors))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
