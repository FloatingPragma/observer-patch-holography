"""Independent endpoint, receiver-support and oscillator checks."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import json

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.mobile_partner import (
    measure as s,
)

t, C, A, D, *_ = s.source.chart(1)
G = nx.Graph(t.seams)
h = np.linalg.pinv((D @ D.T).toarray())
S = json.loads((s.HERE / "result.json").read_bytes())
U = S["unit"]


def test_replay():
    assert s.run() == S


def price(k, q):
    w, i, j, p = q
    base = np.zeros(80)
    base[[48, 52, 54, 55, i, j]] = 1
    base[[53 if k >= 2 else w, p if k % 2 else 56]] = -3
    return base @ h @ base / 18


def prices(k, sites):
    w, i, j, p = sites.T
    q = np.zeros((len(w), 80))
    v = np.arange(len(w))
    q[:, [48, 52, 54, 55]] = 1
    q[v, i] = q[v, j] = 1
    q[v, 53 if k >= 2 else w] = -3
    q[v, p if k % 2 else 56] = -3
    return np.einsum("ij,ij->i", q @ h, q) / 18


def complete():
    free = set(range(80)) - s.FIXED
    far = free - set().union(*(G[i] for i in s.FIXED))
    # Choose the colours first. Either the weak site links both or
    # they touch directly and the weak site joins one.
    rows = []
    for i, j in combinations(sorted(far), 2):
        options = (
            (set(G[i]) | set(G[j])) if G.has_edge(i, j) else (set(G[i]) & set(G[j]))
        )
        for w in (options & far) - {i, j}:
            rows.extend((w, i, j, p) for p in free - {w, i, j})
    return np.array(rows)


def test_endpoints_and_controls():
    candidates = complete()
    assert len(candidates) == 29181
    for k, record in enumerate(S["rows"]):
        start = price(k, s.START)
        d = price(k, s.FINISH) - start
        r = prices(k, candidates) - start
        assert abs(d - float(Fraction(record["shift"]))) < 1e-12
        mismatch = min(abs(r).min(), abs(r - d).min())
        assert mismatch > 1e-6
        v = price(k, record["closest"][0]) - start
        assert abs(mismatch - min(abs(v), abs(v - d))) < 1e-12
        assert np.count_nonzero(abs(r) <= abs(d) + 1e-12) == record["wide"]
    case = S["rows"][-1]

    # Require that no other role assignment fits even for weak-centred triples.
    def ways(row):
        w, i, j, p = map(int, row)
        colours = [48, 52, 54, 55, i, j]
        weak = [w, p, 53, 56]

        def helper(rest, avail, negative):
            if not rest:
                return int(negative == 0)
            a = rest[0]
            result = 0
            for b in rest[1:]:
                for c in avail:
                    if (
                        sum(G.has_edge(x, y) for x, y in combinations([a, b, c], 2))
                        >= 2
                    ):
                        result += helper(
                            [t for t in rest if t not in (a, b)],
                            set(avail) - {c},
                            negative - int(c in (53, p)),
                        )
            return result

        return helper(colours, set(weak), 1)

    limit = float(Fraction(case["tight"]["price"]))
    count = 0
    visible = []
    for row, x in zip(candidates, r, strict=True):
        if abs(x) > limit + 1e-12 or not G.has_edge(row[1], row[2]):
            continue
        if ways(row) == 1 and abs(x) <= abs(d):
            count += 1
            assert abs(x) >= abs(float(Fraction(case["tight"]["signed_price"]))) - 1e-12
        w, i, j, p = map(int, row)
        bare = sum(
            all(
                any(G.has_edge(t, r) for t in pair)
                for r, pair in zip(placement, [(i, j), (48, 52), (54, 55)], strict=True)
            )
            for placement in permutations([w, p, 56, 53], 3)
        )
        if bare == 1 and ways(row) == 1:
            visible.append(x)
    assert len(visible) > 0 and all(abs(x - limit) < 1e-12 for x in visible)
    assert count == case["tight"]["signed_count"] == 10


def test_exact_guard():
    for k in [2, 3]:
        for j, guard in enumerate(S["rows"][k]["guard"]):
            pattern = [s.START, s.FINISH][j]
            colours, lows = s.cfg(pattern, k)
            free = set(range(80)) - set(colours + lows)

            # Test same individual signs. The last two groups exchange
            # neither their weak polarity nor their paired measurements.
            def result(u, v):
                contacts = (pattern[1:3], s.PAIRS[1])
                possibilities = [(u, v), (v, u)] if k == 3 else [(u, 56), (v, 56)]
                return sum(
                    all(
                        any(G.has_edge(a, i) for i in pair)
                        for a, pair in zip(weak, contacts, strict=True)
                    )
                    for weak in possibilities
                )

            data = Counter(result(i, j) for i, j in combinations(free, 2))
            assert [data[i] for i in range(3)] == guard["answers"]
            for a, b, c in guard["tests"]:
                assert result(a, b) == 1 and result(c, b) == 0
            assert len(free) == 72
    rows = S["global_test"]["rows"]
    assert all(sum(row["parts"][1:]) == 0 for row in rows[:4] + rows[6:])
    assert rows[6]["other"] and not rows[7]["other"]
    for row in rows[4:6]:
        triples, p = row["example"]
        assert not nx.is_connected(G.subgraph(sum(triples, [])))
        assert all(nx.is_connected(G.subgraph(v)) for v in triples)


def test_resonances():
    # Independent c5 radiation prices from the symmetric seam Laplacian.
    c = C.toarray()
    lam = np.linalg.eigvalsh((c / A) @ c.T)[-26:]
    e = np.sqrt(4 * lam - lam**2 / 9)
    assert np.max(abs(e - np.asarray(S["lines"]) / U)) < 1e-13

    def energies(n):
        sel = np.array(list(combinations_with_replacement(range(26), n)), int)
        return e[sel].sum(axis=1)

    words = [energies(n) for n in range(6)]
    output = np.concatenate(words)
    output = output[output <= 2 * max(e) + 1]
    sites = complete()
    for k in (2, 3):
        start = price(k, s.START)
        transfer = price(k, s.FINISH) - start
        full = np.array(
            [
                (0, i, j, p)
                for i, j in combinations(s.AVAILABLE, 2)
                for p in (set(s.AVAILABLE) - {i, j} if k == 3 else [0])
            ]
        )
        a = prices(k, full) - start
        a = a[(abs(a) > 1e-12) & (abs(a - transfer) > 1e-12)]
        for key, levels in [
            ("all_windows", a),
            ("whole_windows", prices(k, sites) - start),
        ]:
            # Sort only once, allowing both reference prices.
            L = np.sort(np.r_[levels, levels - transfer])
            for n, x in enumerate(S["rows"][k][key]):
                shift = price(k, x["sites"]) - start - x["reference"] * transfer
                delta = (
                    shift
                    + sum(e[i - 1] for i in x["output"])
                    - sum(e[i - 1] for i in x["input"])
                )
                assert abs(abs(delta) - x["floor"] / U) < 1e-13
                targets = (words[n][:, None] - output).ravel()
                j = np.searchsorted(L, targets)
                err = min(
                    np.min(abs(L[(j - i).clip(0, len(L) - 1)] - targets))
                    for i in [0, 1]
                )
                assert abs(err - abs(delta)) < 1e-13
