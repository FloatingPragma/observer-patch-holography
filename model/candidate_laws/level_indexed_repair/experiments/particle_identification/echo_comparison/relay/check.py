"""Bound the two duration sums using other matched payments in the same books."""
from bisect import bisect_left
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

P = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
A, B, C, R = (P[x] for x in ("A", "B", "C", "R"))

# Receipt endpoints are integers. Launch endpoints are (credit, first payee).
# The five gaps are paired by observer. Each list of neighbours specifies
# direct echoes to fit, in that order, inside the indicated local interval.
EARLY = (
    (A, (2298, 7), (2301, 7), (7,)),
    (A, 2347, (2349, 7), ()),
    (B, 2089, (2094, 39), (385, 577)),
    (B, 2118, 2119, ()),
    (C, (663, 146), 665, (146, 782)),
)
LATE = (
    (A, (3351, 513), (3354, 513), (513, 7, 1025)),
    (A, (3359, 1025), 3361, (1025, 513)),
    (B, (2825, 39), 2827, (39, 577)),
    (B, 2833, 2834, (385,)),
    (C, 834, (835, 782), (146,)),
)


def next_payment(books, u, threshold, v):
    """First issue to v at or after the specified credit at u, matched by ordinal."""
    sends = books[u].outgoing[v]
    i = bisect_left(sends, threshold)
    return u, int(sends[i]), v, int(books[v].incoming[u][i])


def enclosed(books, u, start, end, neighbours):
    credit = start if isinstance(start, int) else start[0]
    chain = []
    for v in neighbours:
        pay = next_payment(books, u, credit, v)
        if not chain and isinstance(start, tuple):
            # Begin with the traced issue itself. A different door at
            # the same credit need not come after the launch.
            assert (pay[1], v) == start
        reply = next_payment(books, v, pay[3], u)
        credit = reply[3]
        chain.extend((pay, reply))
    if isinstance(end, int):
        assert credit <= end and (chain or start < end)
    else:
        assert credit <= end[0]
    return chain


def compare(books, routes, gaps, signs):
    # Exact linear identity. A launch is uniquely identified here by
    # payer, credit and payee, even when the payer issues several times.
    ends = Counter()
    for path, sign in zip(routes, signs, strict=True):
        u, k, v, _ = path[0]
        _, _, y, j = path[-1]
        ends[u, (k, v)] -= sign
        ends[y, j] += sign
    charges = []
    for u, start, end, neighbours in gaps:
        ends[u, start] += 1
        ends[u, end] -= 1
        charges.extend(enclosed(books, u, start, end, neighbours))
    assert not any(ends.values())
    return charges


def wait_counts(routes):
    # Each reissue uses the relay's own count. Exclude origin and final reader.
    gaps = Counter()
    for path in routes:
        for (_, _, v, received), (u, sent, _, _) in zip(path, path[1:]):
            assert v == u and received <= sent
            gaps[sent-received] += 1
    return gaps


def check():
    P["check"]()
    bank = R["acquire"](1477, False)
    prior = json.loads((P["DISPATCH"] / "results.json").read_text())[0]
    assert sha256(bank.tape).hexdigest() == prior["tape_sha256"]
    books = {int(u): R["journal"](bank.a, u, bank.words(u))
             for u in np.flatnonzero(bank.a.active)}
    paths = R["Paths"](books, bank.a)
    routes = {}
    for src in (A, B, C):
        marks = paths.marks(src)
        for u, k, v, j, previous, hops in P["EARLY"] + P["LATE"]:
            if u != src:
                continue
            row = paths.row(marks, v)
            assert bisect_left(row, k)+1 == j and (row[j-2], row[j-1]) == (previous, k)
            route = paths.trace(marks, u, k, v, j)
            assert len(route) == hops and route[0][:3] == (u, k, k)
            assert all(marks[paths.start[x]+s] == k for x, _, s, _, _ in route)
            assert all(next_payment(books, x, s, y) == (x, s, y, t)
                       for x, _, s, y, t in route)
            routes[u, k] = [(x, s, y, t) for x, _, s, y, t in route]
    early = [routes[u, k] for u, k, *_ in P["EARLY"]]
    late = [routes[u, k] for u, k, *_ in P["LATE"]]
    a = compare(books, early, EARLY, (-1, -1, -1, 1, 1))
    b = compare(books, late, LATE, (1, 1, 1, -1, -1))
    assert [e[-1] for e in a[1::2]] == [2299, 2091, 2094, 664, 665]
    assert [e[-1] for e in b[1::2]] == [3352, 3353, 3354, 3360, 3361, 2826, 2827, 2834, 835]
    print("Early", a)
    print("Late", b)
    positive = Counter(sum(early[:3], a))
    negative = Counter(sum(early[3:], []))
    # Cancel exact payments even if charges can change from issue to issue.
    assert positive & negative == Counter({(0, 2298, 7, 2299): 1,
                                           (781, 663, 146, 962): 1,
                                           (782, 1021, 781, 665): 1})
    assert ((positive-negative).total(), (negative-positive).total()) == (49, 37)
    print("Early excess waiting strictly exceeds 49 minimum flights minus 37 maximum flights")
    r, s = wait_counts(early[:3]), wait_counts(early[3:])
    assert r == {0: 7, 1: 15, 2: 17} and s == {0: 13, 1: 14, 2: 10, 3: 1}
    assert (s.total()-r.total(), sum(k*(s[k]-r[k]) for k in s.keys() | r.keys())) == (-1, -12)
    # Stop the interval at B one credit before the second reply.
    try:
        enclosed(books, B, 2089, 2093, (385, 577))
    except AssertionError:
        pass
    else:
        raise AssertionError("An out-of-window return was used")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
