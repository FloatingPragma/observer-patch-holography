"""Independent gauge, inventory, connected sets and oscillator arithmetic."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import comb

import networkx as nx
import numpy as np
import sympy as sp
from sympy.polys.galoistools import gf_gcd, gf_pow_mod, gf_sub

from model.candidate_laws.reciprocal_seam.openwave.row_13.isolated_groups import (
    study as s,
)

R = json.loads((s.HERE / "result.json").read_text())


def test_spectrum():
    t, c, *_ = s.prior.loc.src.chart(1)
    L = sp.Matrix((c.T @ c).toarray().astype(int)) * sp.diag(
        *[1 / sp.Rational(x) for x in t.areas]
    )
    coeff = (4 * L - L * L / 9).charpoly().all_coeffs()
    assert coeff[-1] == 0 and coeff[-2] != 0
    # Exact numbers of roots in the extension fields. A degree 52
    # polynomial splitting over F_(331^52) without any proper factors,
    # then the 2-cycle and two 25-cycles over F_293.
    for p, cts in [(331, {4: 0, 26: 0, 52: 52}), (293, {1: 0, 2: 2, 5: 0, 25: 50})]:
        f = []
        for a in coeff[:-1]:
            u, v = map(int, a.as_numer_denom())
            f.extend([u * pow(v, -1, p) % p, 0])
        f.pop()
        assert len(f) == 53
        X = [1, 0]
        for d, r in cts.items():
            h = gf_pow_mod(X, p**d, f, p, sp.ZZ)
            assert len(gf_gcd(f, gf_sub(h, X, p, sp.ZZ), p, sp.ZZ)) == 1 + r


def test_inventory_and_splits():
    t, _, _, D, *_ = s.prior.loc.src.chart(1)
    D = D.toarray().astype(int)
    g = nx.Graph(t.seams)
    G = sp.Matrix((D @ D.T)[:-1, :-1]).inv()
    den = int(sp.ilcm(*[a.q for a in G]))
    H = np.zeros((80, 80), object)
    H[:-1, :-1] = np.array((den * G).tolist(), object).astype(object)
    H = np.vectorize(int, otypes=[object])(H)
    assert not H[-1].any()
    assert np.array_equal((D @ D.T)[:-1, :] @ H[:, :-1], den * np.eye(79, dtype=object))
    # Exhaust load 10 in (colour, upper, lower, double) order.
    allowed = {
        (n, m + d)
        for n, u, m, d in product(range(11), repeat=4)
        if n + u + m + 2 * d == 10 and n == 3 * (m + d)
    }
    assert allowed == {(0, 0), (3, 1), (6, 2)}

    def charge(col, minus):
        v = np.zeros(80, dtype=object)
        v[list(col)] = 1
        v[list(minus)] = -3
        return v

    def price(v):
        flow = D.T @ H @ v
        assert np.array_equal(D @ flow, den * v)
        return F(int(flow @ flow), 18 * den**2)

    target = set()
    prices = {}
    p = s.search.PRIME
    assert sp.isprime(p) and den % p == 0
    j = next(k for k in range(78, 0, -1) if H[k, k] % p)
    f = H[:, j] % p
    assert not ((np.outer(f, f) - f[j] * H) % p).any()
    for idx, chart in enumerate(R["charts"]):
        c = sum(chart["pairs"], [])
        a, b, x, y = chart["weak"]
        for key, record in chart["branches"].items():
            v = charge(c, [a if key[0] == "L" else x, b if key[1] == "L" else y])
            w = price(v)
            assert w == F(record["price"]) > 0
            assert sum(v[[a, b, x]]) + 6 == -v[y]
            assert record["cuts"] == [v[h] + 2 for h in (a, b, x)]
            prices[w] = record
            target.update([(k * (f @ v)) % p for k in (-1, 1)])
        for i, k in enumerate("LU"):
            diff = F(chart["branches"][k + "L"]["price"]) - F(
                chart["branches"][k + "U"]["price"]
            )
            assert float(diff) == chart["neutral_excess"][i]
            if idx < 2:
                assert (diff > 0) == (idx == 0)
    assert R["residues"] == len(target) == 24 and len(prices) == 12
    # Small support: every choice of the one negative and three positives.
    tri = np.array(list(combinations(range(80), 3)))
    sums = np.array(f, dtype=np.int64)[tri].sum(axis=1) % p
    assert not set(sums).intersection((k + 3 * v) % p for k in target for v in f)
    assert R["small_candidates"] == 0
    # Reuse the modular candidate generator with the opposite grounding.
    # Distinct placements are rechecked directly by flux energy.
    matches = defaultdict(set)
    cases = list(s.search.scan(f, sorted(target)))
    assert len(cases) == R["candidates"] == 54
    for h, (c, neg) in cases:
        v = charge(c, neg)
        assert f @ v % p == sorted(target)[h]
        w = price(v)
        if w in prices:
            matches[w].add((c, neg))
    for w, r in prices.items():
        assert len(matches[w]) == r["equal_patterns"]
        if r["equal_patterns"] == 1:
            c, _ = next(iter(matches[w]))
            assert nx.is_connected(g.subgraph(c))
        if r["split"]:
            split = r["split"]
            groups = split["groups"]
            sites = sum(groups, [])
            assert len(set(sites + [split["probe"]])) == 10
            assert all(nx.is_connected(g.subgraph(t)) for t in groups)
            assert not nx.is_connected(g.subgraph(sites))
            col = tuple(sorted(sites[1::3] + sites[2::3]))
            assert any(
                col == cols
                and set(neg) <= set(sites[::3] + [split["probe"]])
                and ((split["probe"] in neg) == (sum(r["cuts"]) == 3))
                for cols, neg in matches[w]
            )

    for r in R["gaps"]["records"]:
        groups = r["groups"]
        sites = sum(groups, [])
        assert all(nx.is_connected(g.subgraph(trip)) for trip in groups)
        assert len(set(sites + [r["probe"]])) == 10 and not nx.is_connected(
            g.subgraph(sites)
        )
        neg = sites[0:6:3] if r["key"][1] == "L" else [sites[6], r["probe"]]
        w = price(charge(sites[1::3] + sites[2::3], neg))
        assert w - F(R["charts"][0]["branches"][r["key"]]["price"]) == F(r["delta"])
    # Independently count unordered disjoint connected triples with at
    # most one adjacent pair. Choose the unlike-charge triple last.
    groups = [
        h
        for h in combinations(range(80), 3)
        if sum(g.has_edge(*p) for p in combinations(h, 2)) >= 2
    ]
    assert len(groups) == 183
    # Group by little connected sets, independently of the matching
    # code. The charged companion is excluded from a positive core.
    for w, r in prices.items():
        counts = [0, 0, 0]
        for tips, neg in matches[w]:
            allowed = [set(t) for t in groups if len(set(t).intersection(tips)) == 2]
            for a, b, c in combinations(allowed, 3):
                core = a | b | c
                if (
                    len(core) != 9
                    or len(core.intersection(neg)) != 2 - sum(r["cuts"]) // 3
                ):
                    continue
                counts[nx.number_connected_components(g.subgraph(core)) - 1] += 1
        assert counts == r["groupings"]
    # Same-energy loss of a neutral member is possible for both signs.
    # Place both uppers on vacancies isolated from all six charged tips.
    for chart in R["charts"][:2]:
        c = sum(chart["pairs"], [])
        a, b, x, y = chart["weak"]
        for key, branch in chart["branches"].items():
            neg = [a if key[0] == "L" else x, b if key[1] == "L" else y]
            vacancies = [
                v for v in g if v not in c + neg and not set(g[v]).intersection(c)
            ]
            assert len(vacancies) >= 2
            assert price(charge(c, neg)) == F(branch["price"])
            assert sum(bool(set(g[v]).intersection(c)) for v in neg + vacancies[:2]) < 3
    a = np.zeros((183, 80), int)
    for i, h in enumerate(groups):
        a[i, list(h)] = 1
    disjoint = a @ a.T == 0
    touching = (a @ (3 * np.eye(80, dtype=int) - D @ D.T) @ a.T) > 0
    free = (disjoint & ~touching).astype(int)
    count = np.sum((free @ free) * (free + 3 * (disjoint & touching))) // 6
    assert count * 3 * 27 * 71 == R["gaps"]["per_sign"]


def test_generator_small_exhaustive():
    # Exercise the split at every fourth index, including residue collisions.
    f = [k % 3 for k in range(10)]
    choices = range(10)
    expect = {
        (c, m)
        for c in combinations(choices, 6)
        for m in combinations(sorted(set(choices) - set(c)), 2)
    }
    assert len(expect) == comb(10, 6) * comb(4, 2)
    tags = sorted(
        {
            (sum(f[i] for i in c) - 3 * sum(f[i] for i in m)) % s.search.PRIME
            for c, m in expect
        }
    )
    assert {case for _, case in s.search.scan(f, tags)} == expect
