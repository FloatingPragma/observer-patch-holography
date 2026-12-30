"""Recover both observers' bins and match every science and reference ticket."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
CLOCK = OLD["CLOCK"]
P, Q = 195, 240


def dates(run, original, chart):
    books = OLD["decode"](run["receipts"])
    pairs = CLOCK["tickets"](books, chart)
    assert set(run["funding"]) == {str(P), str(Q)}
    assert Counter(units for _, units in run["funding"][str(P)]) == {3: 79, 6: 3}
    assert Counter(units for _, units in run["funding"][str(Q)]) == {3: 40, 1: 1}
    paired_count = sum(len(word) for word in books.values())
    assert paired_count == 2 * len(pairs)
    erased = defaultdict(set)
    marks = {P: [], Q: []}
    notices = []
    for u in (P, Q):
        for pos, units in run["funding"][str(u)]:
            if units == 1:
                assert u == Q and books[u][pos - 1] == 3 + chart[Q][1].index(P)
                continue
            assert units == 3 or (u == P and units == 6)
            for turn in range(pos, pos + units, 3):
                assert set(books[u][turn : turn + 3]) == {0, 1, 2}
                for send in range(turn, turn + 3):
                    v, receipt = pairs[u, send]
                    assert send not in erased[u] and receipt not in erased[v]
                    erased[u].add(send)
                    erased[v].add(receipt)
                    if v == (Q if u == P else P):
                        if units == 3:
                            marks[u].append((send, receipt))
                        elif turn == pos:
                            notices.append((send, receipt))
    stripped = {
        str(u): bytes(word for i, word in enumerate(book) if i not in erased[u]).hex()
        for u, book in books.items()
    }
    assert {u: word for u, word in stripped.items() if word} == original

    local, at_partner = zip(*marks[P], strict=True)
    remote, at_buyer = zip(*marks[Q], strict=True)
    assert [bisect_left(local, i) for i in at_buyer] == [
        bisect_left(at_partner, i) for i in remote
    ]
    start_send = next(i for i, w in enumerate(books[P]) if i not in erased[P] and w < 3)
    prefix = (
        [i for i in local if i < start_send],
        [j for j in at_buyer if j < start_send],
    )
    assert tuple(map(len, prefix)) == (37, 19)
    for rows in (prefix, (local, at_buyer)):
        low, high = CLOCK["admissible_rates"](*CLOCK["brackets"](*rows))
        assert low < 2 < high
    arrivals = [
        (i, chart[P][1][w - 3])
        for i, w in enumerate(books[P])
        if i not in erased[P] and w >= 3
    ]
    assert [u for _, u in arrivals] == [Q, 242, 152]
    bins = {}
    for (event, payer), (send, receipt) in zip(arrivals, notices, strict=True):
        i = bisect_left(local, event) - 1
        j = bisect_left(at_buyer, event) - 1
        assert local[i] < event < local[i + 1]
        assert at_buyer[j] < event < send and remote[j] < receipt < remote[j + 1]
        assert all(k in erased[P] for k in range(event + 1, send + 1))
        bins[payer] = i - len(prefix[0]) + 1, j - len(prefix[1]) + 1
    assert bins[Q] == (0, 0)
    return bins


def measure():
    """Return observed (science, reference) bins at 195, keyed by source dose."""
    source = OLD["readfile"](HERE.parent / "tickets.json.gz")
    chart = {int(u): neighbours for u, neighbours in source["chart"].items()}
    fine = OLD["readfile"](HERE / "books.json.gz")
    coarse = OLD["readfile"](HERE.parent / "clocks.json.gz")
    result = {}
    for dose in (356, 358):
        key = str(dose)
        original = source["cases"][key]["benches"]["short"]["combined"]
        prior, _, _, _ = CLOCK["verify"](coarse[key]["short"], original, chart)
        assert prior[242] == ((14, 10) if dose == 356 else (12, 9)) and prior[152] == (
            16,
            12,
        )
        bins = dates(fine[key], original, chart)
        assert bins[242] == ((21, 10) if dose == 356 else (18, 9)) and bins[152] == (
            24,
            12,
        )
        result[dose] = (bins[242][0], bins[152][0])
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bins = measure()
    bounds = {n: CLOCK["elapsed_ratio"](*marks) for n, marks in bins.items()}
    assert bounds[356] == (Fraction(20, 24), Fraction(22, 24))
    assert bounds[358] == (Fraction(17, 24), Fraction(19, 24))
    assert bounds[356][0] - bounds[358][1] == Fraction(1, 24)
    print("195's (science, reference) bins:", bins)
    print("Open ratio intervals with uniform marks within each run:", bounds)
