"""Compare passive new measurements and bound which old clock marks could reach them."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from barriers import paths_to  # noqa: E402


def load(name):
    with gzip.open(HERE / name, "rt") as stream:
        return json.load(stream)


def variance(values):
    mean = Fraction(sum(values), len(values))
    return sum((v - mean) ** 2 for v in values) / len(values)


def read():
    clocks = load("clocks.json.gz")
    tables = load("mark-map.json.gz")
    source = load("../marks.json.gz")["marks"]
    links = {}
    source_by_arm = defaultdict(list)
    joint = Counter()
    pairs = 0
    positive = {}
    comparisons = {}
    issue_count = 0
    for case, table in tables.items():
        seed, mask = case.split("/")
        if table["sites"]:
            links[seed] = {int(h): v for h, v in table["sites"].items()}
    for case, table in sorted(tables.items()):
        seed, mask = case.split("/")
        # Graphs are reciprocal here; explicitly check all directed adjacencies.
        graph = links[seed]
        assert all(h in graph[k] for h, row in graph.items() for k in row)
        original = table["known"]
        populations = {}
        phases = set()
        ref = clocks[case + "/" + table["firstArm"]]
        full_books = defaultdict(set)
        for arm, changed in table["changes"].items():
            key = case + "/" + arm
            entry = clocks[key]
            n = sum(end - start for start, end in source[key])
            assert entry["current"] == n - 6
            source_by_arm[seed, arm].append(n - 6)
            assert set(entry["differences"]) <= {"known"}
            assert [r[0] for r in changed] == entry["differences"].get("known", [])
            recovered = original.copy()
            for h, m, k in changed:
                assert [m, k] != original[h]
                recovered[h] = [m, k]
            populations[arm] = {}
            phases.add(entry["phase"])
            for origin, dst in ((0, 43), (43, 0)):
                i = int(origin == 43)
                col = [row[i] for row in recovered]
                assert all(col[h] <= col[origin] for h in graph)
                cut, toward = paths_to(dst, graph, col)
                assert (
                    col[origin]
                    == entry["flights"][0]["frames"][str(origin)]["startCredit"]
                )
                populations[arm][origin] = (col, cut, toward)
            assert entry["flights"] == ref["flights"]
            issue_count += sum(flight["issues"] for flight in entry["flights"])
            for h, b in entry["clearing"].items():
                full_books[h].add(
                    (b["startCredit"], b["startVersion"], b["words"], tuple(b["peer"]))
                )
        assert len(phases) == 1
        for h, books in full_books.items():
            joint["differentClearing" + h] += int(len(books) > 1)
        case_bounds = {}
        for a, b in combinations(sorted(populations), 2):
            pairs += 1
            sides = {}
            for origin, dst in ((0, 43), (43, 0)):
                upper = []
                for first, second in ((a, b), (b, a)):
                    col = populations[first][origin][0]
                    other, cut, toward = populations[second][origin]
                    delta, site = max((col[h] - floor, h) for h, floor in cut.items())
                    upper.append(max(0, delta))
                    if delta > 0 and str(dst) not in positive:
                        path = [site]
                        while path[-1] != dst:
                            path.append(toward[path[-1]])
                        assert col[site] - max(other[h] for h in path) == delta
                        positive[str(dst)] = dict(
                            case=case,
                            highArm=first,
                            lowArm=second,
                            mark=col[site],
                            path=path,
                            otherMarks=[other[h] for h in path],
                        )
                sides[str(dst)] = upper
            case_bounds[a + "/" + b] = sides
            exact = all(not any(row) for row in sides.values())
            joint["allFutureBoth"] += int(exact)
        comparisons[case] = case_bounds
    assert (len(clocks), pairs, joint["allFutureBoth"], issue_count) == (
        224,
        496,
        495,
        286384,
    )
    return dict(
        trials=len(clocks),
        pairs=pairs,
        flights=3 * len(clocks),
        issues=issue_count,
        independentSourceVariances={
            f"{s}/{a}": str(variance(v)) for (s, a), v in sorted(source_by_arm.items())
        },
        totals=dict(joint),
        possibleMarkExamples=positive,
        bounds=comparisons,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = read()
    f = HERE / "readings.json"
    encoded = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.record:
        f.write_text(encoded)
    assert f.read_text() == encoded
    print(
        result["trials"],
        "trials,",
        result["pairs"],
        "pairs,",
        result["totals"],
        "and",
        result["issues"],
        "future transfers.",
    )
