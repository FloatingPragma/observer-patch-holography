"""Check the fixed binary source assay and its finite calibration domain."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ACCEPT = {(0, 1, 1), (0, 2, 1), (0, 2, 2), (1, 0, 0), (2, 2, 1), (2, 2, 2)}


def distributions(rows, axes):
    return [
        Counter(tuple(word[i] for i in axes) for word in words)
        for words in zip(*rows, strict=True)
    ]


def rates(tables, yes):
    return [(sum(a[w] for w in yes), sum(b[w] for w in yes)) for a, b in tables]


def lower_arity(data):
    homes = range(4)
    examined = 0
    for n in (1, 2):
        for axes in combinations(homes, n):
            tables = [distributions(rows, axes) for rows in data]
            support = sorted(
                set().union(*(counter for pair in tables for counter in pair))
            )
            for k in range(len(support) + 1):
                for words in combinations(support, k):
                    examined += 1
                    totals = set(rates(tables, words))
                    if len(totals) == 1:
                        ((a, b),) = totals
                        assert a == b
    return examined


def choose_three(data):
    winner = None
    for axes in combinations(range(4), 3):
        tables = [distributions(rows, axes) for rows in data]
        allowed = sorted(
            set().union(*(b for a, b in tables)) - set().union(*(a for a, b in tables))
        )
        for k in range(len(allowed) + 1):
            for words in combinations(allowed, k):
                totals = set(rates(tables, words))
                if len(totals) != 1:
                    continue
                ((a, b),) = totals
                assert a == 0
                key = (b, -k)
                if winner is None or key > winner[0]:
                    winner = (key, axes, words)
    assert winner[0] == (6, -6) and winner[1] == (1, 2, 3) and set(winner[2]) == ACCEPT


def check():
    original = json.loads((HERE / "remote-readings.json").read_text())
    fresh = json.loads((HERE / "fresh-remote-readings.json").read_text())
    original_pairs = [r["measuredPhasePairs"] for r in original.values()]
    n = lower_arity(original_pairs)
    choose_three(original_pairs)
    results = {}
    for seed, r in {**original, **fresh}.items():
        tables = distributions(r["measuredPhasePairs"], (1, 2, 3))
        a, b = rates([tables], ACCEPT)[0]
        if seed in original:
            assert (a, b) == (0, 6)
        delta = Q(b - a, 16)
        rows = r["measuredPhasePairs"]
        by_43 = distributions(rows, (2,))
        positive = {w for w in by_43[1] if by_43[1][w] > by_43[0][w]}
        local_a, local_b = rates([by_43], positive)[0]
        local_delta = Q(local_b - local_a, 16)
        assert str(local_delta) == r["turnTVAt43"]
        results[seed] = dict(
            fixedThreeBalancedHits=a,
            fixedThreeOpposedHits=b,
            fixedGain=str(delta),
            locallySelectedTurnsAt43=sorted(w[0] for w in positive),
            balancedAt43=local_a,
            opposedAt43=local_b,
            localGain=str(local_delta),
        )
    return dict(numberOfSmallerBinaryReaders=n, sourceReadingsByOpening=results)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "assay.json"
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "Fixed source readout, smaller detector controls and two fresh opening tests verified."
    )
