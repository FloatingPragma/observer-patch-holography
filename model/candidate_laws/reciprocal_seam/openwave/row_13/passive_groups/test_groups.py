"""An independent real-valued solve and Cartesian verification of the small matching sets."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement as multisets
import json
import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.passive_groups import (
    measure as s,
)

R = json.loads((s.HERE / "result.json").read_bytes())
T, C, A, D, *_ = s.source.old.source.chart(1)
G = nx.Graph(T.seams)
M = np.linalg.pinv((D @ D.T).toarray())
LINES = (
    np.array(json.loads((s.source.old.HERE / "result.json").read_bytes())["lines"])
    / s.UNIT
)


def shapes():
    states = []
    for r in R["forms"]:
        code = r["id"]
        q = np.zeros(80)
        q[[14, 15, 29, 31, 33, 35]] = 1
        q[32 if code[0] == "L" else 70] = -3
        q[17 if code[1] == "L" else 19] = -3
        if code.endswith("T"):
            q[29], q[70] = q[70], q[29]
        states.append(q)
    return states


Q = shapes()


def work(q):
    return q @ M @ q / 18


def variants(q):
    blocked = nx.Graph([(i, j) for i, j in G.edges if q[i] != q[j]])
    # Matchings are independent sets of its line graph.
    for c in [[], *nx.enumerate_all_cliques(nx.complement(nx.line_graph(blocked)))]:
        z = q.copy()
        for i, j in c:
            z[i], z[j] = q[j], q[i]
        yield work(z) - work(q), z.tolist()


def test_replay():
    assert s.run() == R


def test_blind_support():
    entries = [list(variants(q)) for q in Q]
    targets = [q.tolist() for q in Q]
    assert len(R["rows"]) == 18
    stationary = []
    for r in R["rows"]:
        i, j = r["pair"]
        a, b = entries[i], entries[j]
        assert [len(a), len(b)] == [R["forms"][u]["choices"] for u in [i, j]]
        prices = np.add.outer([u for u, _ in a], [u for u, _ in b])
        hits = abs(prices) < 1e-12
        pairs = sorted(
            [targets.index(a[lo][1]), targets.index(b[h][1])]
            for lo, h in np.argwhere(hits)
        )
        assert pairs == sorted(r["after"])
        change = float(Fraction(r["change"]))
        nonzero = prices[~hits]
        assert abs(min(abs(nonzero)) - abs(change)) < 1e-12
        result = 0.0
        for k, path, parts in zip([i, j], r["routes"], r["parts"], strict=True):
            z = Q[k].copy()
            stock = set([32, 70, 17, 19, 33, 35, 14, 15, 29, 31])
            assert nx.is_matching(G, path)
            for u, v in path:
                z[u], z[v] = z[v], z[u]
                if (u in stock) != (v in stock):
                    stock.symmetric_difference_update({u, v})
            assert sorted(map(len, nx.connected_components(G.subgraph(stock)))) == parts
            result += work(z) - work(Q[k])
        assert abs(result - change) < 1e-12
        stationary.append(abs(change))
    assert min(stationary) > 3.78e-7


def test_windows():
    for x in R["witness"]:
        quote = (
            float(Fraction(x["change"]))
            + sum(LINES[i - 1] for i in x["output"])
            - sum(LINES[i - 1] for i in x["input"])
        )
        assert abs(abs(quote) - x["floor"] / s.UNIT) < 5e-14
        # Independent nearest-neighbour search for each extremum.
        left, right = ([d for d, _ in variants(Q[k])] for k in x["pair"])
        values = np.add.outer(left, right).ravel()
        costs = np.sort(values[abs(values) > 1e-12])
        out = np.array(
            [
                sum(LINES[i] for i in w)
                for n in range(6)
                for w in multisets(range(26), n)
            ]
        )
        out = out[out < 2 * max(LINES) + 2.1]
        best = 1.0
        for a in multisets(range(26), len(x["input"])):
            target = sum(LINES[k] for k in a) - out
            j = costs.searchsorted(target)
            for offset in (-1, 0):
                best = min(
                    best,
                    np.min(abs(target - costs[(j + offset).clip(0, len(costs) - 1)])),
                )
        assert abs(best - x["floor"] / s.UNIT) < 1e-13


def test_response_and_control():
    for k, x in enumerate(Q):
        raw = Q[0].copy()
        E = D.toarray().T @ M @ raw
        E[T.seams.index((32, 70))] += 3 * (k >= 2)
        E[T.seams.index((17, 19))] += 3 * (k % 2)
        E[T.seams.index((29, 70))] -= 4 * (k >= 4)
        assert np.linalg.norm(D @ E - x) < 1e-12
        assert abs(E @ E / 18 - work(x) - R["forms"][k]["radiation"] / s.UNIT) < 1e-12
        e = T.seams.index((17, 19))
        assert not C.toarray()[e].any()
        v, p = R["forms"][k]["bridge"]
        assert abs(v * (v + 2 * E[e]) - p) < 1e-12
    # The regrouped control keeps the odd colour evidence on both sides.
    c = R["control"]
    for w in c["partners"]:
        assert all(
            nx.is_connected(G.subgraph([i, *p]))
            for i, p in zip(w, c["pairs"], strict=True)
        )
        core = set(w + sum(c["pairs"], []))
        assert nx.is_connected(G.subgraph(core)) == (32 in w)
    det = s.source.src.colour_arms()[0]
    for i, j in combinations(range(6), 2):
        corr = 0
        for word, sign in det.items():
            z = list(word)
            z[i], z[j] = z[j], z[i]
            corr += sign * det.get(tuple(z), 0)
        assert corr == (-48 if i // 2 == j // 2 else 0)


def test_first_loss_and_unread_count():
    # The reported minima must actually destroy even a connected set of nine.
    for include, parity, value in [
        (False, 0, 4.293457971454069e-7),
        (False, 1, 1.323426513212410e-6),
        (True, 0, 3.78112963158855e-7),
        (True, 1, 7.036120153451202e-7),
    ]:
        rows = [
            r
            for r in R["rows"]
            if (include or r["pair"][1] < 4) and all(v % 2 == parity for v in r["pair"])
        ]
        best = min(rows, key=lambda r: abs(Fraction(r["change"])))
        assert abs(float(abs(Fraction(best["change"]))) - value) < 1e-16
        assert min(map(max, best["parts"])) < 9
    for k in (2, 4):
        p = (R["forms"][2]["occupation"] + R["forms"][k]["occupation"]) / s.UNIT
        assert 1 - np.exp(-p) * (1 + p + p * p / 2) < (
            0.0000361 if k == 2 else 0.001090
        )
    for z in R["rows"]:
        assert min(z["lower"]) > 3500
        for v in z["after"]:
            assert sum(i % 2 for i in v) == sum(i % 2 for i in z["pair"])


def test_same_booking():
    # A controlled upper-vacancy exchange costs zero on every eligible case.
    # It changes the control, but cannot affect any protected pattern.
    for q in Q:
        assert q[32] != 0 or q[70] != 0
    control = R["control"]
    assert 32 in control["partners"][0] and 70 not in control["partners"][0]
    move = s.source.src.swap_term(4, 0)
    assert (move.left, move.right, move.flux) == (0, 4, 0)
    b = s.source.src.swap_term(5, 4)
    c = s.source.src.swap_term(4, 5)
    assert (b.flux, c.flux) == (3, -3)
    assert b.amplitude == c.amplitude == 1


def test_without_a_second_copy():
    one = Fraction(21874914091839856, 123719185638730910529)
    assert set(G[13]) & set(G[35]) == {33} and 13 not in G[35]
    for k, r in enumerate(R["forms"][:4]):
        values = variants(Q[k])
        positive = [abs(d) for d, _ in values if abs(d) > 1e-12]
        assert abs(min(positive) - float(Fraction(r["alone"]))) < 1e-13
        assert Fraction(r["alone"]) >= one
        if k >= 2:
            q = Q[k].copy()
            q[[13, 33, 14, 32]] = q[[33, 13, 32, 14]]
            assert abs(work(q) - work(Q[k]) - float(one)) < 1e-12
            assert q[13] == q[35] == 1 and q[33] == 0
