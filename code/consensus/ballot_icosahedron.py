"""Exhaustive counts for the ballot of the paper "Observable normal forms" on the face graph of an icosahedron.

Each of the twenty triangular faces holds a bit and is joined to the three faces that share an edge with it.
A face is lit when it disagrees with all of its neighbours. The script counts, over all 2**20 words, the words
with no lit face (settled), the words whose lit faces include two neighbours (more than one settled word), the
independent sets of the graph, and the words that reach a unanimous word under some order and under every fair
order (part (c) of the theorem "The ballot").
"""
from itertools import combinations, product
import json
import sys

PHI = (1 + 5 ** 0.5) / 2


def icosahedron_faces():
    pts = []
    for a, b in product((-1, 1), repeat=2):
        pts += [(0, a, b * PHI), (a, b * PHI, 0), (a * PHI, 0, b)]
    def near(p, q):
        return abs(sum((x - y) ** 2 for x, y in zip(p, q)) - 4) < 1e-9
    edges = {(i, j) for i, j in combinations(range(12), 2) if near(pts[i], pts[j])}
    faces = [t for t in combinations(range(12), 3)
             if (t[0], t[1]) in edges and (t[0], t[2]) in edges and (t[1], t[2]) in edges]
    assert len(pts) == 12 and len(edges) == 30 and len(faces) == 20
    return faces


def face_graph():
    faces = icosahedron_faces()
    nbr = [[j for j in range(20) if j != i and len(set(faces[i]) & set(faces[j])) == 2] for i in range(20)]
    assert all(len(n) == 3 for n in nbr)
    return nbr


def main():
    nbr = face_graph()
    n = 20
    nmask = [sum(1 << j for j in nbr[i]) for i in range(n)]
    full = (1 << n) - 1

    def independent(s):
        return all(not (s >> i & 1) or not (s & nmask[i]) for i in range(n))

    indep = sum(1 for s in range(1 << n) if independent(s))
    settled = unanimous_settled = several = some_order = every_fair = 0
    for w in range(1 << n):
        lit = 0
        for i in range(n):
            m = nmask[i]
            ones = w & m
            if (w >> i) & 1:
                if ones == 0:
                    lit |= 1 << i
            elif ones == m:
                lit |= 1 << i
        if lit == 0:
            settled += 1
            if w in (0, full):
                unanimous_settled += 1
        if not independent(lit):
            several += 1
        reach_some = reach_every = False
        for c in (0, 1):
            other = (full ^ w) if c == 1 else w   # vertices holding 1 - c
            holding_c = full ^ other
            if independent(other):
                reach_some = True
                if lit & holding_c == 0:
                    reach_every = True
        some_order += reach_some
        every_fair += reach_every
    out = {"words": 1 << n, "settled": settled, "unanimous_settled": unanimous_settled, "more_than_one_settled_word": several,
           "independent_sets": indep, "reach_unanimous_some_order": some_order,
           "reach_unanimous_every_fair_order": every_fair}
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
