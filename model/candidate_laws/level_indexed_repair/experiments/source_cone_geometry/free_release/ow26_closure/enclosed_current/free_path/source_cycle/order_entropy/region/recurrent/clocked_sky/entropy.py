"""Recover the regional register on observer 33's marks from two local frequencies."""

from collections import Counter
from fractions import Fraction as Q
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SKY = run_path(str(HERE / "read.py"))
DRIVE = run_path(str(HERE / "continuous/read.py"))


def distribution(counts):
    n = counts.total()
    return tuple(Q(counts[i, j], n) for i in range(3) for j in range(3))


def decode(a, b):
    """a is 0's frequency of door 1; b is 7's frequency of door 2."""
    x = (1 - b - 5 * a / 3) / 2
    y = b - a / 3
    return (x, x, y, a / 2, a / 2, 0, a / 3, a / 3, a / 3)


def recover(histogram):
    n = histogram.total()
    a = Q(sum(k for (d, _), k in histogram.items() if d == 1), n)
    b = Q(sum(k for (_, d), k in histogram.items() if d == 2), n)
    inferred = decode(a, b)
    assert inferred == distribution(histogram)
    return a, b, inferred


def entropy(p):
    return -sum(float(x) * log(x) for x in p if x)


def main():
    rec = HERE.parent
    r = SKY["R"]
    panels, cases, cycles = [
        r["load"](p)
        for p in (
            rec.parents[2] / "books.json.gz",
            rec / "books.json.gz",
            rec / "cycles.json.gz",
        )
    ]
    standard = None
    for key, panel in panels.items():
        for d in (0, 1):
            rows, _, inside = SKY["counts"](panel, cases[key], cycles[key], (33, d))
            components = []
            for row in rows:
                bins = Counter()
                for state, k in row.items():
                    bins[inside[state]] += k
                a, b, inferred = recover(bins)
                components.append((bins.total(), a, b, inferred))
            if standard is None:
                standard = components
            assert components == standard
    # The decoding map is affine. Its identity on the four normalized
    # donor components extends to arbitrary nonnegative funding mixtures.
    assert [c[0] for c in standard] == [9, 3, 21, 3]
    plan = DRIVE["F"]["forecast"]()
    data = DRIVE["F"]["R"]["load"](HERE / "continuous/books.json.gz")
    observed = DRIVE["read_grants"](panels["2026/1"], data)
    pos = len(DRIVE["F"]["WARM"])
    p0 = None
    for phase in ("equal", "centre"):
        n = len(plan[phase]["payers"])
        rows = observed[pos : pos + n]
        DRIVE["count_program"](rows, plan[phase])
        pos += n + (5 if phase == "equal" else 0)
        for d in (0, 1):
            hist = Counter(
                (last[0], last[7]) for _, _, end, last in rows[:-1] if end == (33, d)
            )
            a, b, p = recover(hist)
            assert (a, b) == (Q(1, 6) if phase == "equal" else Q(2, 15), Q(1, 3))
            assert p[5] == 0 and a * b > 0
            if p0 is None:
                p0 = p
            regions = [sum(p[i : i + 3]) for i in (0, 3, 6)]
            leaf = [sum(p[i::3]) for i in range(3)]
            mutual = entropy(regions) + entropy(leaf) - entropy(p)
            modular = -sum(float(v) * log(r) for v, r in zip(p, p0, strict=True) if v)
            relative = sum(
                float(v) * log(v / r) for v, r in zip(p, p0, strict=True) if v
            )
            assert abs(modular - entropy(p) - relative) < 1.0e-12
            print(
                phase,
                d,
                "marks",
                hist.total(),
                "two marginal readings",
                a,
                b,
                "joint entropy",
                entropy(p),
                "mutual information",
                mutual,
                "reference surprisal",
                modular,
                "relative entropy",
                relative,
            )
    assert pos == len(observed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
