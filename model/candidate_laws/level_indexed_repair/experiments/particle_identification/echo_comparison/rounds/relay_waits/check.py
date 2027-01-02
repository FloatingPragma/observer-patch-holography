"""Compare local credit counts on opposed duration sums. No common clock input."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))

# (A, B, C, first issue credit), multiplicity, P and Q lengths, counts by k.
CASES = {
    1477: (
        ((0, 151, 8, 3025), 1, (74, 84), (-18, 5, 3, 0)),
        ((50, 151, 7, 2976), 1, (62, 76), (-17, -2, 5, 0)),
        ((194, 151, 25, 1631), 3, (52, 46), (5, -2, 4, -1)),
    ),
    20270131: (
        ((8, 194, 25, 3065), 1, (36, 42), (-8, 2, 0, 0)),
        ((194, 32, 151, 1641), 1, (24, 24), (0, -4, 4, 0)),
        ((200, 781, 8, 1289), 1, (46, 42), (6, 2, -4, 0)),
    ),
}


def counts(routes):
    return Counter(sent - got for route in routes for _, got, sent, _, _ in route[1:])


def certificate(seed):
    raw = decompress((HERE.parent / f"{seed}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["CASES"][seed][0]
    panel = json.loads(raw)
    table = panel["readings"]
    traces = {tuple(row[:4]): row[4:] for row in panel["traces"]}
    hits = {row[4] for row in R["scan"](table)[1]}
    # Controls for the strict sum inequalities alone, not complete datings.
    if seed == 1477:
        assert len(hits) == 40
        for legs in hits:
            R["check_reports"](table, traces, legs)
            paths = [traces[leg][3] for leg in legs]

            def cost(routes):
                return sum(
                    n * (6 if k == 0 else 16 if k == 1 else 59)
                    for k, n in counts(routes).items()
                )

            assert cost(paths[:4]) > cost(paths[4:])
    else:
        for omit, prices in enumerate(((4, 2, 3), (2, 9, 3), (2, 9, 10))):
            results = [
                sum(n * price for n, price in zip(case[-1][:3], prices))
                for case in CASES[seed]
            ]
            assert [i for i, v in enumerate(results) if v <= 0] == [omit]
    links, waits, positive = Counter(), Counter(), 0
    for key, multiplicity, lengths, expected in CASES[seed]:
        (legs,) = [r for r in hits if (r[0][0], r[0][1], r[2][1], r[0][2]) == key]
        R["check_reports"](
            table, traces, legs
        )  # strict order including the last arrival
        paths = [traces[leg][3] for leg in legs]
        assert tuple(sum(map(len, part)) for part in (paths[:4], paths[4:])) == lengths
        difference = counts(paths[:4])
        difference.subtract(counts(paths[4:]))
        assert difference == Counter(dict(enumerate(expected)))
        for _ in range(multiplicity):
            waits.update(difference)
            positive += lengths[0] - 4
            for i, route in enumerate(paths):
                for x, _, _, y, _ in route:
                    links[x, y] += 1 if i < 4 else -1
        print(seed, key, "last report", legs[-1], "differences", expected)
    # A directed flight cancels against an identical directed link in the other sum.
    plus, minus = (+links).total(), (-links).total()
    if seed == 1477:
        assert (plus, minus) == (137, 143)
        # Published 0,32,781 lemma. Option --native checks its ten matched flights
        # and relay counts directly from settlement, including exact ticket overlaps.
        for _ in range(3):
            plus += 37
            minus += 49
            waits.update({0: 13, 1: 14, 2: 10, 3: 1})
            waits.subtract({0: 7, 1: 15, 2: 17})
            positive += 38
        assert waits == Counter({0: -2, 1: -6, 2: -1})
        assert (plus, minus, positive) == (248, 290, 386)
    else:
        assert waits == Counter({0: -2})
        assert (plus, minus, positive) == (51, 53, 94)
    assert plus < minus and all(x <= 0 for x in waits.values())
    print(
        "Flights +/−",
        plus,
        minus,
        "positive relay terms",
        positive,
        "relay difference",
        waits,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Use python3 -IBS check.py or python3 -IB check.py --native")
    if sys.argv[1:]:
        run_path(str(HERE.parents[1] / "relay/check.py"))["check"]()
    for seed in CASES:
        certificate(seed)
