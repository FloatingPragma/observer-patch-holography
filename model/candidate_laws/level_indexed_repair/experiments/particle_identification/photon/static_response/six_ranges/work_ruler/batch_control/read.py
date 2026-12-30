"""Compare the positive-gain shapes of 24 finite panels with three cycle standards."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[2]
BATCH = HERE.parents[1] / "work"
SURVEY = run_path(str(BATCH / "read.py"))
CYCLES = run_path(str(STATIC / "read.py"))
PAIRS = tuple(combinations(range(6), 2))
MOUNTS = {"near": (), "one": (0,), "far": tuple(range(6))}


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def distances(response):
    matrix = SURVEY["squared_ranges"](response)
    return [matrix[i][j] for i, j in PAIRS]


def error(observed, template):
    """Minimize max_i |g*template_i/observed_i - 1| over g>0."""
    ratios = [Fraction(t, x) for t, x in zip(template, observed, strict=True)]
    low, high = min(ratios), max(ratios)
    assert low > 0
    return (high - low) / (high + low)


def outlet_witness(original, row):
    site, rim = original["sites"][0], original["sites"][6]
    assert (site, rim) == (32670721, 32670726)

    def records(k):
        outgoing, incoming = original["chart"][str(original["sites"][k])]
        return [
            ("to", outgoing[w]) if w < 3 else ("from", incoming[w - 3])
            for w in bytes.fromhex(row["books"][k])
        ]

    outside = records(6)
    assert outside[:5] == [
        ("from", site),
        ("from", site),
        ("to", 32670725),
        ("from", site),
        ("to", site),
    ]
    assert records(0)[12] == ("from", rim)
    assert not any(ev == ("from", rim) for ev in records(0)[:12])
    assert outside.count(("to", site)) == records(0).count(("from", rim))
    return outside[:5]


def check():
    all_cases = load(BATCH / "books.json.gz")
    tally = Counter()
    best = []
    for level, filename in (("1", "small.json.gz"), ("202", "books.json.gz")):
        cases = all_cases[level]
        original = load(STATIC / filename)
        _, reference, _ = CYCLES["read_records"](original, MOUNTS)
        shapes = {m: distances(reference[m]) for m in MOUNTS}
        for n in SURVEY["DOSES"]:
            result = []
            for actual in MOUNTS:
                columns = [
                    SURVEY["bought_issues"](cases[f"{actual}/{n}/{j}"], original)
                    for j in range(6)
                ]
                panel = distances(columns)
                residual = {m: error(panel, t) for m, t in shapes.items()}
                winners = tuple(
                    m for m, e in residual.items() if e == min(residual.values())
                )
                tally[(actual, winners)] += 1
                best.append(min(residual.values()))
                result.append("/".join(winners))
            print(level, n, *result)
        if level == "202":
            outlet_witness(original, cases["near/24/0"])
    assert tally == Counter({(m, ("far",)): 8 for m in MOUNTS})
    assert min(best) == Fraction(439, 22945) and max(best) == Fraction(149, 2932)
    print("Best relative residuals:", min(best), "to", max(best))
    print(
        "Each actual mounting classified far in all eight panels; two-sided return confirmed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
