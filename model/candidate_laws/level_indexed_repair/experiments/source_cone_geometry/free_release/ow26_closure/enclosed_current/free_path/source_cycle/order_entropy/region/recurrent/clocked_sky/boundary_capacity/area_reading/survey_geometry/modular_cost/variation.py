"""Sharp deletion distances on a common preparation, without an optimizer."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DATA = run_path(str(HERE / "supported.py"))
LEAVES = DATA["LEAVES"]
SITES = DATA["OM"]["SITES"]
PLANS = ((7, 0, 65), (65, 0, 7), (65, 0, 33))


def report(p):
    turns = DATA["TURN"](p)
    leaf, d = p[-1]
    back = DATA["OM"]["PANEL"]["doors"][str(leaf)].index(0)
    j = (d - back) % 3
    assert j in (1, 2)
    return str(turns) + ("a" if j == 1 else "b")


def tests():
    samples = DATA["load"]()
    # load retains the order of the opening tuples in each bank.
    starts = tuple(map(DATA["code"], DATA["OM"]["OPENINGS"]))
    for order, bank in samples.items():
        for j in range(len(order) - 1):
            retained = order[:j] + order[j + 1 :]

            def both(s):
                x = bank[s]
                a = x[:j] + x[j + 1 :]
                b = samples[retained][s]
                return (" ".join(map(report, a)), " ".join(map(report, b)))

            yield (order, j), [both(s) for s in starts]


def upper(counts, tests):
    assert len(counts) == 54 and all(type(w) is int and w >= 0 for w in counts)
    total = sum(counts)
    assert total > 0
    largest = 0
    for values in tests.values():
        delta = Counter()
        for (a, b), w in zip(values, counts, strict=True):
            delta[a] += w
            delta[b] -= w
        largest = max(largest, sum((+delta).values()))
    return Fraction(largest, total)


def rotate(o, r):
    return tuple(LEAVES[(LEAVES.index(i) + r) % 3] if i else 0 for i in o)


def lower(rows, tests, rotate_tests):
    scores = [0] * 54
    total = 0
    for order, j, cap, table in rows:
        assert type(cap) is int and cap > 0
        assert all(type(y) is int and 0 <= y <= cap for y in table.values())
        for r in range(3 if rotate_tests else 1):
            total += cap
            for i, (a, b) in enumerate(tests[rotate(order, r), j]):
                scores[i] += table.get(a, 0) - table.get(b, 0)
    print("certificate min, max, total", min(scores), max(scores), total)
    return Fraction(min(scores), total)


def main():
    raw = dict(tests())
    middle = {
        o: [(a == b) for a, b in v]
        for (o, j), v in raw.items()
        if len(o) == 3 and j == 1
    }
    assert len(middle) == 24
    blind = []
    for a, b in combinations(middle.values(), 2):
        blind.append(sum(x and y for x, y in zip(a, b, strict=True)))
    assert len(blind) == 276 and min(blind) > 0
    print(
        "All 276 pairs of middle deletions can miss. Minimum silent openings:",
        min(blind),
    )
    data = json.loads((HERE / "variation.json").read_text())
    for name, k, target in (
        ("pair", 2, Fraction(0)),
        ("three", 3, Fraction(1, 17)),
        ("all3", 3, Fraction(509, 4014)),
        ("all4", 4, Fraction(139, 583)),
    ):
        tests_here = {
            (o, j): v
            for (o, j), v in raw.items()
            if (o in PLANS and j == 1 if name == "three" else len(o) <= k)
        }
        counts = data[name]["counts"]
        assert upper(counts, tests_here) == target
        if target:
            assert (
                lower(data[name]["tests"], tests_here, name.startswith("all")) == target
            )
        print(name, len(tests_here), "comparisons, sharp worst-case distance", target)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions and no arguments.")
    main()
