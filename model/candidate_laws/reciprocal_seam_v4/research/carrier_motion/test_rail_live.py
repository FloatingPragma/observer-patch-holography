"""Direct field recursion independent of the K convolution and the contact bounds."""

import functools
import json
import operator
from collections import defaultdict
from fractions import Fraction as F

import sympy as sy

from . import rail_live as r


def test_release_and_two_arrays():
    result = json.loads(json.dumps(r.make()))
    assert result == r.read("rail_live")
    assert [a["six_visible_dimension"] for a in result["arrays"]] == [16, 15]
    assert [a["seven_only"]["later_rank"] for a in result["arrays"]] == [3, 1]
    assert max(a["separate_stops"]["gain"] for a in result["arrays"]) == 11982
    assert F(result["volume"]["mean_triple_product_lower"]) > F(722, 100000)


def test_direct_insertions():
    c, g, edges, _, P, _, _ = r.inputs()
    links = functools.reduce(operator.iadd, r.snap.arrays(g, edges), [])
    L = list(map(r.decode, r.read("rail_live")["calibration"]))
    plan = [
        (j, k, a) for j, layer in enumerate(r.MATCHES, 1) for k in layer for a in [0, 1]
    ]
    A = [r.matrix(L, P, t) for t in range(1, 8)]
    assert len(plan) == 28
    for i, (j, k, a) in enumerate(plan):
        E = defaultdict(F)
        z = [F()] * len(g.area)
        for t in range(j, 8):
            if j == t and a:
                r.qr.fb.add(E, edges[k], F(1))
            E, z = r.qr.fb.step(g, (E, z))
            if j == t:
                r.qr.fb.add(E, edges[k], F(1 - 2 * a))
            assert sy.Matrix([E[d] for d in links]) == A[t - 1][:, i]
    assert c.edges == edges[:10]


def test_no_early_recombination_or_incoming_reverse():
    c, _, _, K, _, layers, _ = r.inputs()
    branches = {(7, 9)}
    rows = r.bounds(K)
    # Include BC and BK in the hardware matchings even when they are inactive.
    for j, layer in enumerate(layers):
        for k in layer:
            a, b = c.tree[k][:2]
            possible = {int(b in pair) - int(a in pair) for pair in branches} - {0}
            if not possible:
                assert k not in r.MATCHES[j]
                continue
            assert possible == {rows[r.TAGS[k]]["sign"]}
            moved = {
                tuple(b if i == a else a if i == b else i for i in pair)
                for pair in branches
                if a in pair or b in pair
            }
            assert not branches.intersection(moved)
            branches.update(moved)
    assert len(branches) == 24
    assert {a for a, b in branches}.isdisjoint({b for a, b in branches})
    assert all(F(z["detuning_second_moment_upper"]) < F(1, 200) for z in rows.values())
