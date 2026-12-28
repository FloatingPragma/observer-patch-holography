"""Which earlier observer books let this ring distinguish the parity-weighted source?"""

from collections import defaultdict
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_modes import AMP, CUT, RING, GATES, after_source, book, load  # noqa: E402


def partition(keys):
    groups = defaultdict(list)
    for m, key in enumerate(keys):
        groups[key].append(m)
    return sorted(groups.values())


def slope(groups):
    return Q(
        sum(max(0, sum((-1) ** m.bit_count() for m in group)) for group in groups), 16
    )


def labels(keys):
    ids = {}
    return tuple(ids.setdefault(k, len(ids)) for k in keys)


def check():
    receipt = {}
    for seed in (1501, 1502):
        orig = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        cold = {int(k): v for k, v in orig["sites"].items()}
        words = [
            book(orig["modes"]["location"]["runs"][str(m)]["words"]) for m in range(16)
        ]
        end = [after_source(cold, w) for w in words]
        # A home reads stocks from its source grants and before/after issues
        # and receipts. Every interior and catcher has its resident unit here.
        for m, board in enumerate(end):
            for h in RING + GATES:
                grant = (board[h]["debit"] - cold[h]["debit"]) - (
                    board[h]["credit"] - cold[h]["credit"]
                )
                pairs = ((0, 3), (2, 9), (4, 13), (6, 1))
                assert grant == sum(
                    pair[(m >> k) & 1] == h for k, pair in enumerate(pairs)
                )

        def local(h, board):
            row = board[h]
            return (row["hand"], row["credit"], row["debit"], *row["sent"])

        keys = [tuple(local(h, board) for h in RING + GATES) for board in end]
        rim = labels(keys)
        groups = partition(rim)
        assert groups == [list(range(k, k + 4)) for k in range(0, 16, 4)]
        # Physical data for the added observer: its own full source-phase issue
        # and receipt words. Within each arm the earlier cold prefix is common.
        combined = {}
        unique = {}
        for h in sorted(cold):
            combined[h] = labels([(rim[m], w.get(h, b"")) for m, w in enumerate(words)])
            unique.setdefault(combined[h], []).append(h)
        scores = {k: slope(partition(k)) for k in unique}
        largest = max(scores.values())
        leaders = [h for h, k in combined.items() if scores[k] == largest]
        def parity(observations):
            return slope(partition(observations)) == Q(1, 2)

        pairs = [
            (a, b)
            for a, b in combinations(sorted(unique, key=lambda k: unique[k][0]), 2)
            if parity(list(zip(a, b, strict=True)))
        ]
        assert parity(list(zip(combined[0], combined[2], strict=True)))
        witness = leaders[0]
        receipt[seed] = dict(
            ringClasses=groups,
            ringOnlySlope=str(slope(groups)),
            addedObserverClasses=len(unique),
            maxOneBookSlope=str(largest),
            numberAtMaximum=len(leaders),
            firstWitness=witness,
            firstWitnessClasses=partition(combined[witness]),
            firstWitnessWords=[w.get(witness, b"").hex() for w in words],
            informativeBooks=sum(len(unique[k]) for k in unique if scores[k] > 0),
            twoBookPartitionPairsWithExactParity=len(pairs),
            leastBooksForParity=(1 if largest == Q(1, 2) else 2),
        )
    return receipt


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    p = HERE / "aperture.json"
    if args.record:
        p.write_text(raw)
    assert raw == p.read_text()
    print(
        "Fresh mechanical ring classes and additional historical-book requirements verified."
    )
