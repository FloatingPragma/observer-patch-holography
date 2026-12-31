"""What relative rates fit the order of every archived letter?"""

from collections import Counter, deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "route.py"))
C = T["C"]
R, G = C["R"], C["G"]


def precedence(books, shared, marks):
    """Propagate the last two reachable marks through individual ordered letters.

    Each book is a chain. A matched receipt has the additional predecessor
    of its issue. No order is imposed between unrelated books.
    """
    left, right = marks
    lower, upper = [], []
    cursor = {u: 0 for u in books}
    latest = {u: (-1, -1) for u in books}
    ready = deque(books)
    sent, waiting = {}, {}
    while ready:
        u = ready.popleft()
        i, j = latest[u]
        book = books[u]
        while cursor[u] < len(book):
            t = book[cursor[u]]
            if t[1] == u and t in shared:
                if t not in sent:
                    waiting[t] = u
                    break
                a, b = sent.pop(t)
                i, j = max(a, i), max(b, j)
            if u == left and t in marks[left]:
                i = marks[left][t]
                if j >= 0:
                    upper.append((i, j))
            if u == right and t in marks[right]:
                j = marks[right][t]
                if i >= 0:
                    lower.append((i, j))
            if t[0] == u and t in shared:
                sent[t] = i, j
                if t in waiting:
                    ready.append(waiting.pop(t))
            cursor[u] += 1
        latest[u] = i, j
    assert not waiting and not sent
    assert all(cursor[u] == len(book) for u, book in books.items())
    return lower, upper


def interval(lower, upper):
    """Eliminate c between i < c + b*j and c + b*s < r with b positive."""
    lo, hi = Fraction(0), None
    for i, j in lower:
        for r, s in upper:
            if j == s:
                assert i < r
            elif j > s:
                if (i-r)*lo.denominator > (j-s)*lo.numerator:
                    lo = Fraction(i-r, j-s)
            elif hi is None or (r-i)*hi.denominator < (s-j)*hi.numerator:
                hi = Fraction(r-i, s-j)
    assert hi is not None and lo < hi
    return lo, hi


def anchors(books):
    marks = {}
    for u, payers in G["PAYERS"].items():
        bits = C["presence"](books[u], u, payers, G["TURNS"])
        origin = G["ANCHOR"]-1
        trained = C["calibrate"](bits, origin)
        assert C["transfers"](bits, origin, trained, G["HOLD"])
        p, q = map(len, trained.values())
        assert C["connections"](p, q, p+q-1) == 1
        assert C["connections"](p, q, p+q-2) == 2
        # The 210 letters end 210 steps at marks 10 through 219.
        # Mark 9 is the beginning of the first of those steps.
        dispatches = R["blocks"](books, u, True)
        marks[u] = {next(iter(sent.values())): i-9 for i, (_, sent) in enumerate(dispatches)
                    if 9 <= i <= 219}
        assert len(marks[u]) == 211
    return marks


def corridor(books, shared):
    """Second derivation from just four extreme comparisons on the unique spine."""
    main = G["MAIN"]
    dispatch, incoming = T["index"]({u: books[u] for u in main})

    def first(leg, i):
        # Both endpoints pay all three exits through this window.
        return T["follow"](leg, 9+i, dispatch, incoming, shared)[1]-9

    assert first(main, 0) == 4 and first(main, 206) == 210
    assert first(main[::-1], 207) == 210
    late = first(main[::-1], 0) - 3
    assert late in (0, 1)
    if late:
        assert first(main[::-1], 1) == 4
    return Fraction(203-late, 210-late), Fraction(210, 203)


def check():
    scores = Counter()
    for row in C["archive"]():
        for trial in row["trials"]:
            if trial["drop"] == 214:
                continue
            books, shared = R["tickets"](row, trial)
            lower, upper = precedence(books, shared, anchors(books))
            offsets = max(i-j for i, j in lower), min(i-j for i, j in upper)
            limits = interval(lower, upper)
            assert all(j-i >= 4 for i, j in lower)
            assert all(i-j >= 3 for i, j in upper)
            assert limits == corridor(books, shared)
            scores[trial["drop"], limits, offsets] += 1
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
