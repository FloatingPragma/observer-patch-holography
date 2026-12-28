"""An independent rank calculation and controls on the observed triples."""
from collections import Counter
from itertools import product
import json
from pathlib import Path

import pytest

from .erasure import MASK, checked, choose, contacts, odd, recover
from ..readings import HERE


def rank(graph, missing):
    # Binary coordinates of a symbol are the two changes relative to slot 0.
    pivots = {}
    for i, row in enumerate(graph):
        if i in missing:
            continue
        sent = [3*i+k for k in range(3)]
        heard = [3*j+graph[j].index(i) for j in row]
        for group in (sent, heard):
            for col in group[1:]:
                v = (1 << group[0]) ^ (1 << col)
                while v:
                    k = v.bit_length()-1
                    if k not in pivots:
                        pivots[k] = v
                        break
                    v ^= pivots[k]
    return len(pivots)


def test_controlled_erasures():
    panels = Path(__file__).with_name("erasure.jsonl").read_text().splitlines()
    assert len(panels) == 2
    for line, n in zip(panels, (20, 80), strict=True):
        panel = json.loads(line)
        g = contacts(n)
        assert panel["n"] == n and tuple(panel["missing"]) == MASK[n]
        assert panel["predicted"] == 256*n//4
        assert sum(panel["slots_then_unresolved"]) == 256*n
        assert all(not set(g[i]).intersection(g[j]) for i in range(n) for j in g[i])
        assert rank(g, set()) == rank(g, MASK[n]) == 3*n-1
        for j in set(range(n)).difference(MASK[n]):
            assert rank(g, {*MASK[n], j}) < 3*n-1
        bad = {*MASK[n], g[MASK[n][0]][0]}
        with pytest.raises(ValueError, match="Underdetermined"):
            recover(g, {i: (3, 3) for i in range(n) if i not in bad})
        # The two symbols at each home are nonlinear labels of a linear
        # space. Test the basis, as well as a nontrivial ordinary book.
        for r in range(3*n):
            pairs = [(3, 3)]*n
            i, k = divmod(r, 3)
            j = g[i][k]
            pairs[i] = (k, 3)
            pairs[j] = (3, g[j].index(i))
            assert recover(g, {h: p for h, p in enumerate(pairs) if h not in MASK[n]}) == pairs
        runs = json.loads((HERE / "books.json").read_bytes())["runs"]
        for book in runs:
            if book["n"] == n:
                pairs = [(odd(tuple(p[0] for p in own)), odd(tuple(p[-1][0] for p in heard)))
                         for own, heard in book["seals"]]
                checked(g, pairs, MASK[n], panel["reversed"])


def test_two_shared_signs_leave_a_leaf_uniform():
    for x, y in product((-1, 1), repeat=2):
        pairs = Counter((odd((x, a, b)), odd((y, c, d)))
                        for a, b, c, d in product((-1, 1), repeat=4))
        assert len(pairs) == 16 and set(pairs.values()) == {1}
        assert Counter(map(choose, pairs)) == {0: 5, 1: 5, 2: 5, 3: 1}


def test_cycle_control():
    # Fix the two signs per internal edge. There is one possible pair of
    # exterior signs at each home on a fully unresolved loop, or none.
    for n, expected in ((5, 2), (6, 4)):
        ways = 0
        for bits in product((-1, 1), repeat=2*n):
            forward, backward = bits[:n], bits[n:]
            ways += all(forward[i] == backward[i-1] and backward[i] == forward[i-1]
                        for i in range(n))
        assert ways == expected
