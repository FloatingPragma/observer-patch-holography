"""Cancel clock readings by comparing two assignments of the very same events."""

from itertools import permutations
from pathlib import Path
from runpy import run_path


P = run_path(str(Path(__file__).with_name("plates.py")))
V, M = P["V"], P["M"]


def turn(p):
    x, y = p
    return -y, x+y


def orbit(p):
    ring = []
    for _ in range(6):
        ring.append(p)
        p = turn(p)
    return ring


def panels():
    # A hit and a miss from each start. The two sets of destinations coincide.
    for a, b in permutations(P["AXES"], 2):
        # Shift the nine-step side to keep every corner fully connected.
        side = (-5, 4) if (a, b) == ((1, 0), (0, 1)) else (-4, 5)
        pts = [tuple(i*x+j*y for x, y in zip(a, b, strict=True))
               for i in (-4, 4) for j in side]
        yield 8, [(p, pts[i ^ 2], pts[i ^ 1]) for i, p in enumerate(pts)]
    for a, b in zip(P["AXES"], ((1, -2), (2, -1), (1, 1)), strict=True):
        pts = [tuple(i*x+j*y for x, y in zip(a, b, strict=True))
               for i in (-6, 5) for j in (-3, 3)]
        yield 11, [(p, pts[i ^ 2], pts[i ^ 1]) for i, p in enumerate(pts)]
    send, take = orbit((-9, 1)), orbit((8, 1))
    yield 17, [(u, take[i], take[i-1]) for i, u in enumerate(send)]


def compare(latest, sites):
    counts = {}
    for h, triples in panels():
        assert sorted(y for _, y, _ in triples) == sorted(z for _, _, z in triples)
        assert len({x for x, _, _ in triples}) == len(triples)
        for p, q, r in triples:
            assert M["norm"]((q[0]-p[0], q[1]-p[1])) == h
            assert M["norm"]((r[0]-p[0], r[1]-p[1])) == h+1
            u, v, w = sites[p], sites[q], sites[r]
            for k in range(1, V["K"]-h+1):
                assert latest(u, v, k+h) == k
                assert latest(u, w, k+h) == k-1
                counts[h] = counts.get(h, 0)+1
    assert counts == {8: 408, 11: 168, 17: 48}
    return counts


def check():
    assert P["moment"](orbit((2, -1))) == tuple(3*n for n in P["moment"](orbit((1, 0))))
    assert (11**2 - 3*6**2, 11**2 + 3*6**2) == (13, 229)
    assert 9**2 * 27 * 4**2 < 8**2 * 23 * 5**2
    assert 289 * 80 * 23 > 243 * 81 * 27
    for level in V["SHA"]:
        for data in V["load"](level):
            graph, slots = V["unpack"](data)
            adj = V["D"]["neighbourhood"](graph)
            *basis, _ = M["layout"](adj)
            sites = M["chart"](adj, *basis)
            panel = {p: sites[p] for _, triples in panels() for row in triples for p in row}
            latest = V["trace"](slots, panel, ())
            counts = compare(latest, sites)
            assert len(panel) == 45
            # Open each of the six destination cuts directly, without
            # computing the set of marks in forward order.
            book = V["D"]["R"]["Books"](data)
            send, take = orbit((-9, 1)), orbit((8, 1))
            for i, p in enumerate(take):
                past = book.past(sites[p], 3*18)
                assert past.get(sites[send[i]], 0) == 3
                assert past.get(sites[send[(i+1) % 6]], 0) == 0
            print(level, len(panel), counts, [sites[p] for p in orbit((-9, 1))],
                  [sites[p] for p in orbit((8, 1))])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
