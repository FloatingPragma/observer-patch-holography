"""Compare stamps that were delivered with causal paths and counts from paired books."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
WIRE = runpy.run_path(str(HERE / "wiring.py"))
BOOKS = runpy.run_path(str(HERE / "books.py"))
CASES = ("3", "reverse", "thin", "2", "4", "202")


def first(front, credit):
    """First completed group reporting at least credit from the other reader."""
    return next((k for k, mark in enumerate(front[2::3], 1) if mark >= credit), None)


def trip(home, away, k):
    reach = first(away, 3*k)
    if reach is None:
        return None
    back = first(home, 3*reach)
    return None if back is None else back-k


def full(book, u, k):
    """Three receipts between successive complete turns on the opening prefix."""
    stop = book.position(u, k)
    offset = 0 if u % 2 else 3
    word = book.words[u][:stop]
    for i, byte in enumerate(word):
        if (byte % 8 >= 3) != (i % 6 >= offset and i % 6 < offset + 3):
            return False
    return all(len({b % 8 for b in word[j:j+3]}) == len(word[j:j+3])
               for j in range(offset, stop, 6))


def echoes(data, book):
    tab = data["mounting"]
    assert WIRE["mount"](book.graph) == tab
    totals, outcomes, matrix = Counter(), Counter(), {}
    links = list(WIRE["links"](tab))
    assert len({(i, j) for i, j, d in links}) == len(links) == 18
    observers = {v for i, j, _ in links for v in (i, j)}
    assert len(observers) == 10 and set(map(int, data["stations"])) == observers
    totals["full"] = sum(full(book, u, 36) for u in observers)
    for (i, j, m, p), (a, b, d) in zip(data["echoes"], links, strict=True):
        assert (i, j) == (a, b)
        assert WIRE["distances"](book.graph, i, 9)[j] == d
        for u, v, own, peer, delay in ((i, j, m, p, d//2), (j, i, p, m, d//2+1)):
            assert len(own) == 48
            for k, mark in enumerate(own, 1):
                assert book.stamp(v, u, k) == mark, (u, v, k)
            for k in range(1, 13):
                predicted = 3*max(0, k-delay)
                totals["last"] += own[3*k-1] == predicted
                totals["first"] += own[3*k-3] == predicted
            gaps = [trip(own, peer, k) for k in (1, 2, 3)]
            matrix[u, v] = gaps
            for gap in gaps:
                outcomes[d, gap] += 1
                totals["matched"] += gap == d
    return totals, outcomes, matrix


def ball_count(n):
    return sum(1+3*r*(r+1) for r in (min(j, n-j) for j in range(n+1)))


def projected(graph, o, v, n):
    """Conditional contact prediction. No recorded clock dates enter."""
    out = WIRE["distances"](graph, o, 2*n)
    end = WIRE["distances"](graph, v, 2*n)
    return {(u, k) for u, d in out.items() if u % 2 == 0 and u in end
            for k in range(1+d//2, 2+n-end[u]//2)}


def counts(book, tab, check_turns):
    o = tab["origin"]
    passed, sizes = 0, {}
    for v in [o] + [a for a, b, c in tab["arms"]]:
        samples = []
        for n in range(1 if v == o else 2, 13):
            predicted = projected(book.graph, o, v, n)
            actual = book.interval(o, 1, v, 1+n)
            if check_turns:
                # Only test stations visited between the two ends. An
                # earlier side history can have irregular intakes.
                for u, k in book.past(v, 3*(1+n)).items():
                    if k and book.stamp(o, u, k) >= 3:
                        assert full(book, u, k)
            passed += actual == predicted
            samples.append(len(actual))
        sizes[v] = samples
    return passed, sizes


def check(key):
    data = BOOKS["load"](key)
    book = BOOKS["Books"](data)
    tab = data["mounting"]
    total, outcomes, matrix = echoes(data, book)
    exact, sizes = counts(book, tab, total["full"] == 10)
    rest = sizes[tab["origin"]]
    total["intervals"] = exact
    total["regular count"] = sum(n0 == ball_count(j) for j, n0 in enumerate(rest, 1))
    if key == "thin":
        assert (exact, total["last"], total["matched"], total["full"]) == (1, 106, 40, 0)
        assert any(len(set(gaps)) > 1 for gaps in matrix.values())
    else:
        assert (exact, total["last"], total["matched"], total["full"]) == (45, 432, 108, 10)
        assert total["regular count"] == {"2": 7, "3": 11, "reverse": 11}.get(key, 12)
        assert rest[5] == 91 and rest[2] == 16
        for left in (1, 4):
            assert len(book.interval(tab["origin"], left, tab["origin"], left+3)) == 16
    return total, outcomes, sizes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for label in CASES:
        scores, gaps, readings = check(label)
        print(label, scores, gaps, readings, flush=True)
