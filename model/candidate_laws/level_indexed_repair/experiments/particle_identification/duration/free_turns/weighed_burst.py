"""Rotate the three launch slots separately at every vertex of the B rings."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE / "weighed_ruler_read.py"))
W = SURVEY["W"]
R, N, K = W["R"], W["N"], W["K"]


def routes():
    path = R["follow"](W["original_chart"](), W["flight_books"](), N)
    replies = [i for i, contact in enumerate(pairwise(path), 1) if contact == (K, N)]
    edges = {tuple(sorted(e)) for e in pairwise(path[replies[-2]:replies[-1]+1])}
    for face, circle in enumerate(SURVEY["hexagons"](edges)):
        for start in range(6):
            yield f"{face}/{start}", circle[start:]+circle[:start]


def read(chart, books, route, hand):
    """Match the two arms and both unused exits from the local books."""
    s, a, b, t, d, c = route
    ports = chart[s][0]
    assert bytes.fromhex(books[str(s)]) == bytes((hand, (hand+1) % 3, (hand+2) % 3))
    order = ports[hand:]+ports[:hand]
    into, _, _ = R["local_clocks"](chart, books)
    assert sum(map(len, into.values())) == 8
    for p, q in ((a, b), (c, d)):
        assert W["A"]["C"]["entries"](chart, books, p) == [s, -q]
        assert W["A"]["C"]["entries"](chart, books, q) == [p, -t]
    exit_, = set(chart[t][0]) - {b, d}
    receipts = [v for v in chart[t][1] if v in {b, d}]
    assert W["A"]["C"]["entries"](chart, books, t) == receipts + [-exit_]
    outside, = set(ports) - {a, c}
    for v, source in ((outside, s), (exit_, t)):
        if v != -1:
            assert W["A"]["C"]["entries"](chart, books, v) == [source]
    return order.index(a), order.index(c)


def reversal(slots):
    """Check the sharp example in arbitrary units with minimum launch gap two."""
    assert sorted(j for j, k in slots) == sorted(k for j, k in slots) == [0, 1, 2]
    gaps = [j-k for j, k in slots]
    assert min(gaps) < 0 < max(gaps) and max(gaps)-min(gaps) == 3
    transit = []
    for j, k in slots:
        launches = [2*i-j-k for i in range(3)]
        assert all(y-x == 2 for x, y in pairwise(launches))
        assert max(launches) < 10
        transit.append((10-launches[j], 10-launches[k]))
    assert all(max(col)-min(col) == 3 for col in zip(*transit, strict=True))


def main():
    data = R["load"]("weighed_burst.json.gz",
                     "d3f5235e155bd7b8a6566bee55d64c8cf0ae8d6d090ea0c0eb2664db4eb4be19")
    chart = {int(k): pair for k, pair in data["chart"].items()}
    reference = W["archive"]()["chart"]
    cases = list(routes())
    assert len(cases) == 252 and len({route[0] for _, route in cases}) == 108
    assert set(data["pulses"]) == {f"{stem}/{j}" for stem, _ in cases for j in range(3)}
    for stem, route in cases:
        for u in route:
            assert chart[u] == reference[str(u)]
        books = [data["pulses"][f"{stem}/{j}"] for j in range(3)]
        reversal([read(chart, book, route, j) for j, book in enumerate(books)])
        rest = [{k: v for k, v in book.items() if int(k) != route[0]} for book in books]
        assert rest[0] == rest[1] == rest[2]
    print("All 252 launches reverse the arm order with identical downstream books.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
