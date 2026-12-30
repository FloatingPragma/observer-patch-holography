"""Bracket acknowledged guide receipts on a third observer's unchanged incoming marks."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "finite.py"))
P, G, U = 1932, 1945, 1950


def brackets(books):
    words = {u: C["word"](books, u) for u in (P, G, U)}
    edges = defaultdict(set)
    reverse = defaultdict(set)
    for u, word in words.items():
        for i in range(1, len(word)):
            edges[u, i - 1].add((u, i))
        for v in words:
            if v != u:
                for i, j in C["transfers"](word, v, words[v], u).items():
                    edges[u, i].add((v, j))
    for node, following in edges.items():
        for v in following:
            reverse[v].add(node)
    marks = [i for i, e in enumerate(words[P]) if e == ("in", 1747)]
    receipts = [i for i, e in enumerate(words[U]) if e == ("in", G)]
    assert len(marks) == 150 and len(receipts) == 300

    def reach(event, graph):
        seen = {event}
        left = [event]
        while left:
            u = left.pop()
            fresh = graph.get(u, set()) - seen
            seen.update(fresh)
            left.extend(fresh)
        return seen

    def dates(ordinal):
        u = (U, receipts[ordinal - 400])
        earlier = reach(u, reverse)
        later = reach(u, edges)
        return max(i + 1 for i, j in enumerate(marks) if (P, j) in earlier), min(
            i + 1 for i, j in enumerate(marks) if (P, j) in later
        )

    return dates


def main():
    model = C["C"]
    block = model["load"](HERE / "feedback/period.json.gz")
    archive = model["load"](HERE / "work_clock/load_test/marks.json.gz")
    plain = {u: z * 150 for u, z in block.items()}
    matched = model["load"](HERE / "reference.json.gz")
    endpoints = (437, 617)
    costs = []
    for extra in (matched, archive["10"]):
        books = plain | extra
        assert books[str(P)] == block[str(P)] * 150
        dates = brackets(books)
        left, right = (dates(mark) for mark in endpoints)
        assert (left, right) == ((18, 20), (108, 110))
        guide = C["word"](books, U)
        marks = [i for i, event in enumerate(guide) if event == ("in", G)]
        first, last = (marks[n - 400] for n in endpoints)
        entries = guide[first + 1 : last + 1]
        incoming = sum(side == "in" for side, _ in entries)
        issued = len(entries) - incoming
        assert incoming == 180
        costs.append(incoming + Fraction(issued, 2))
        print(
            "1932 brackets", left, right, "1950 received and issued", incoming, issued
        )
    assert costs == [Fraction(363, 2), Fraction(387, 2)]
    assert costs[1] / costs[0] == Fraction(129, 121)
    assert Fraction(92, 88) == Fraction(23, 22) < costs[1] / costs[0]
    # Four boundary gaps remain outside the common interior's 88 gaps.
    assert Fraction(4, 88) * Fraction(16, 11) == costs[1] / costs[0] - 1
    print("Recorded count bracket 88 to 92. Half-weight ratio", costs[1] / costs[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
