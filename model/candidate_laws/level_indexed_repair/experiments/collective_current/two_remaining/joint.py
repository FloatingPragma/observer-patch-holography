"""Two missing contacts predict a pair of positive tickets at one receiver."""

from collections import Counter
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "gap_reader.py"))


class Arm(NamedTuple):
    first: int
    second: int
    intake: int
    target: int
    ordinal: int


def reply(books, u, i, v):
    """Which intake at v immediately paid into intake i at u?"""
    if v in books:
        for h, n in books[u].intakes[i].tickets:
            if h == v:
                return books[v].paid[u][n - 1]
    return None


def forecast(books, x, i):
    source = books[x]
    event = source.intakes[i]
    if event.reserve or len(event.tickets) != 1 or event.last is None:
        return None
    if i + 1 >= len(source.intakes) or len(source.intakes[i + 1].tickets) != 3:
        return None
    (c, n), = source.dispatch[i]
    k = reply(books, x, i + 1, c)
    if k is None or books[c].received[x][n - 1] != k:
        return None

    arms = []
    for a in reader["skipped"](source, i):
        j = reply(books, x, i + 1, a)
        if j is None or j + 1 >= len(books[a].intakes):
            return None
        first = books[a].intakes[j]
        d = first.last
        if first.reserve or len(first.tickets) != 2 or d == x:
            return None
        # The return through c fixes the next intake at x. It pays
        # both arms first, fixing a's next intake without any clock.
        r = reply(books, a, j + 1, d)
        if r is None:
            return None
        second = books[d].intakes[r]
        if second.reserve or len(second.tickets) != 2 or second.last == a:
            return None
        previous = 3 + second.credit - 2
        arms.append(Arm(a, d, r, second.last, (previous + 2) // 3 + 1))
    left, right = arms
    y = left.target
    if y != right.target or y == c or y is None:
        return None
    if len({x, left.first, left.second, right.first, right.second, y}) != 6:
        return None
    return arms


def earlier(books, arms):
    """Identify the sole possible other ticket with the receiver withheld."""
    tags = [reader["appointments"](books, a.second, a.intake, a.target) for a in arms]
    witnesses = set(pair for tag in tags for pair in tag.items())
    assert len(witnesses) <= 1
    return next(iter(witnesses), None), sum(bool(tag) for tag in tags)


def check(receiver, arms, witness):
    j, k = [receiver.received[a.second][a.ordinal - 1] for a in arms]
    assert j == k
    if witness is not None:
        h, n = witness
        assert j > 0 and receiver.received[h][n - 1] == j - 1
        assert receiver.intakes[j - 1].tickets == (witness,)
    return j


def score(books, counts, outcomes=None):
    """Select from the original books. Read follow-up words only for scoring."""
    for x, book in books.items():
        for i, t in enumerate(book.intakes):
            if len(t.tickets) != 1 or t.reserve:
                continue
            counts["starts"] += 1
            arms = forecast(books, x, i)
            if arms is None:
                continue
            y = arms[0].target
            if y not in books:
                counts["edge"] += 1
                continue
            # Repeat with the predicted destination physically removed.
            blind = {h: b for h, b in books.items() if h != y}
            assert forecast(blind, x, i) == arms
            witness, paths = earlier(blind, arms)
            counts["witnesses", paths] += 1
            receiver = (outcomes if outcomes is not None else books)[y]
            j = check(receiver, arms, witness)
            event = receiver.intakes[j]
            counts["read"] += 1
            counts["two_only"] += len(event.tickets) == 2
            counts["unequal"] += arms[0].ordinal != arms[1].ordinal
            counts["late"] += j >= len(books[y].intakes)
            other = receiver.received[arms[0].second]
            if len(other) > arms[0].ordinal:
                assert other[arms[0].ordinal] != j
                counts["shifted"] += 1
            yield x, t.credit, arms, witness, event


def audit():
    totals, examples = {}, {}
    for level, seed, books in reader["openings"](fresh=True):
        counts = totals.setdefault(level, Counter())
        for record in score(books, counts):
            if record[3] and level not in examples:
                examples[level] = (seed, *record)
        del books
    return totals, examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, examples = audit()
    for level in results:
        print(level, dict(results[level]), examples.get(level))
