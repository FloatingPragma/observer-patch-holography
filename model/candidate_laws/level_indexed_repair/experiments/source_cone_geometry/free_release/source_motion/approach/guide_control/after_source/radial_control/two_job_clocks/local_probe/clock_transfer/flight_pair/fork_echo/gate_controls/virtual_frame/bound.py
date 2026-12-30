"""Bound the common transit from the complete three-pilot comparisons."""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "clock.py"))
SHIFTS = (Q(0), Q(1, 4), Q(1, 2))


def constrain(data, upper):
    graph, paired, _, _, parents, order, anchors = data
    scale = lcm(4, upper.denominator)
    hop = int(scale * upper)
    # Work with times of issue. Every pilot anchor is a receipt exactly
    # one hop later, so the shared subtraction cancels between two anchors.
    times = {u: int((j - SHIFTS[ch]) * scale) for u, (ch, j) in anchors.items()}
    strongest = {}
    reduced = upper
    witness = None
    for v in order:
        best = None
        for u, n in parents[v].items():
            if u in strongest:
                val, root, expense = strongest[u]
                candidate = (val + n * hop, root, expense + n)
                if best is None or candidate[0] > best[0]:
                    best = candidate
        if v in times:
            if best is not None:
                val, root, expense = best
                # The path contains a strictly ordered local pair at every
                # inter-transfer step. Equality is a weak endpoint only.
                if val >= times[v] and expense > 0:
                    limit = Q(times[v] - times[root], scale * expense)
                    if limit <= reduced:
                        reduced = limit
                        witness = (anchors[root], anchors[v], expense)
                elif val > times[v]:
                    raise ValueError("Lower constraint fails at this trial hop")
            best = (times[v], v, 0)
        if best is not None:
            strongest[v] = best
    return reduced, witness


def weak_witness(data, hop):
    graph, signed, start, received, parents, order, anchors = data
    scale = lcm(4, hop.denominator)
    leg = int(hop * scale)
    prior = {}
    for u in order:
        earliest = max(
            (prior[p] + n * leg for p, n in parents[u].items()),
            default=-2 * len(order) * scale,
        )
        if u in anchors:
            ch, j = anchors[u]
            target = int((j - SHIFTS[ch]) * scale) - leg
            assert earliest <= target
            earliest = target
        prior[u] = earliest
    dates = {u: prior[start[u]] + received[u] * leg for u in graph}
    assert all(dates[p] <= dates[v] for v, ps in graph.items() for p in ps)
    assert all(dates[b] - dates[a] == leg for a, b in signed.items())


def main():
    books = []
    for label, _, graph, _, axes in CLOCK["trials"]():
        books.append((label, CLOCK["OPTICS"]["prepare"](graph, axes)))
    bound = Q(1, 2)
    while True:
        next_bound = min(constrain(book, bound)[0] for _, book in books)
        if bound == next_bound:
            break
        assert 0 < next_bound < bound
        bound = next_bound
    witnesses = []
    for label, book in books:
        weak_witness(book, Q(0))
        weak_witness(book, bound)
        endpoint, witness = constrain(book, bound)
        assert endpoint == bound
        if witness:
            witnesses.append((label, witness))
    assert len(witnesses) == len(books) and bound == Q(1, 4)
    print("Sharp upper bound under the three fixed pilot settings:", bound)
    print("Binding histories:", len(witnesses), "of", len(books))
    print(
        "One signed path (source axis/date, end axis/date, net hop coefficient):",
        witnesses[0],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
