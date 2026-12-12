"""Independent resistance census and tolerance calculation on the Level 1 archive."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire

HERE = Path(__file__).parent
RESULT = json.loads((HERE / "result.json").read_bytes())
UNIT = 10**12


def resistance():
    chart, _, _, incidence, _, digest = acquire.chart(1)
    assert RESULT["manifest_sha256"] == acquire.PINS[0]
    assert RESULT["archive_sha256"] == digest
    g = nx.Graph(chart.seams)
    assert len(g) == 80 and g.number_of_edges() == 105
    L = (incidence @ incidence.T).toarray().astype(int)
    # Ground owner 17 for this check, with a common exact denominator.
    active = [i for i in range(80) if i != 17]
    D = DomainMatrix.from_list(L[np.ix_(active, active)].tolist(), ZZ)
    inverse, den = D.inv_den()
    G = np.zeros(L.shape, dtype=object)
    G[np.ix_(active, active)] = np.array(inverse.to_list(), dtype=object)
    assert np.array_equal(L @ G @ L, L.astype(object) * den)
    diag = G.diagonal()
    r = diag[:, None] + diag[None, :] - 2 * G
    assert np.min(r) == 0 and np.max(r) < 6 * den
    return g, r.tolist(), int(den), G


def charges(positive):
    words = []
    for a, b, c, m in product(range(3), repeat=4):
        row = [1] * 9 + [-3 * positive]
        for j, k in enumerate((a, b, c)):
            row[3 * j + k] = -3 if ((j == m) == positive) else 0
        words.append(row)
    Q = np.array(words, dtype=object)
    assert (Q.sum(axis=1) == 0).all() and (np.abs(Q).sum(axis=1) == 12).all()
    # Only opposite-sign pairs increase w in its resistance form.
    # The six colours and two lowers give 36 in products, hence
    # w <= 36 max(R)/18 < 12 and Var(w) <= E[w²] <= 12 E[w].
    for i, j in combinations(range(10), 2):
        cov = Q[:, i] @ Q[:, j]
        if positive:
            expected = -81 if j == 9 else -27 if i // 3 == j // 3 else 0
        else:
            expected = 0 if j == 9 else -81 if i // 3 == j // 3 else -9
        assert cov == expected
    return Q


def candidates(rows, limit):
    """Sorted lower bounds. Disjoint triples are unordered."""
    rows.sort()
    for i, (a, t) in enumerate(rows):
        if 3 * a > limit:
            break
        for j in range(i + 1, len(rows)):
            b, u = rows[j]
            if a + 2 * b > limit:
                break
            if not set(t).isdisjoint(u):
                continue
            used = set(t + u)
            for k in range(j + 1, len(rows)):
                c, v = rows[k]
                if a + b + c > limit:
                    break
                if used.isdisjoint(v):
                    yield t, u, v


def positive_layouts(R, den):
    # 108 mu = sum over the nine sites of 6 R_ip and its two
    # own-triple resistances. First drop sites, then triples, which
    # cannot fit even with the cheapest other distinct addresses.
    limit = int(F(607, 1000) * 108 * den)
    for p in range(80):
        others = [x for x in range(80) if x != p]
        cheap = {
            i: 6 * R[p][i] + sum(sorted(R[i][j] for j in others if i != j)[:2])
            for i in others
        }
        rank = sorted(others, key=cheap.get)

        def fits(cost, t):
            return (
                cost + sum([cheap[j] for j in rank[:9] if j not in t][: 9 - len(t)])
                <= limit
            )

        possible = [i for i in rank if fits(cheap[i], (i,))]
        rows = []
        for t in combinations(possible, 3):
            bill = 6 * sum(R[p][i] for i in t) + 2 * sum(
                R[i][j] for i, j in combinations(t, 2)
            )
            if fits(bill, t):
                rows.append((bill, tuple(sorted(t))))
        for groups in candidates(rows, limit):
            yield sum(groups, ()) + (p,)


def neutral_layouts(R, den):
    # 324 mu = 18 times the three internal sums plus the distances
    # from each site to the six members of the other triples.
    limit = int(F(596655633, 10**9) * 324 * den)
    nearest = [sorted(range(80), key=row.__getitem__)[:9] for row in R]
    rows = []
    inside = {}
    for t in combinations(range(80), 3):
        inside[t] = 18 * sum(R[i][j] for i, j in combinations(t, 2))
        low = sum(sum([R[i][j] for j in nearest[i] if j not in t][:6]) for i in t)
        rows.append((inside[t] + low, t))
    # Only triples small enough to join two others require exact cross terms.
    minimum = min(rows)[0]
    viable = [(v, t) for v, t in rows if v + 2 * minimum <= limit]
    cross = {
        (t, u): 2 * sum(R[i][j] for i in t for j in u)
        for (_, t), (_, u) in combinations(sorted(viable), 2)
    }
    for t, u, v in candidates(viable, limit):
        full = (
            inside[t] + inside[u] + inside[v] + cross[t, u] + cross[t, v] + cross[u, v]
        )
        if full <= limit:
            # The outside upper carries zero. One free site represents all 71.
            core = t + u + v
            yield core + (min(set(range(80)) - set(core)),)


def canonical(sites):
    return tuple(sorted(tuple(sorted(sites[k : k + 3])) for k in (0, 3, 6))), sites[9]


def test_work_bound():
    g, R, den, G = resistance()
    result = RESULT["floor"]
    assert RESULT["unit"] == UNIT and result["cap"] == 607 * 10**9
    assert result["deficit"] == 10**6 and result["penalty"] == 1100
    assert F(RESULT["budget"]) == F(1, 150)
    for positive, layouts, name in [
        (True, positive_layouts, "positive"),
        (False, neutral_layouts, "neutral"),
    ]:
        q = charges(positive)
        seen = set()
        split = {}
        for sites in layouts(R, den):
            key = canonical(sites)
            assert key not in seen and len(set(sites)) == 10
            seen.add(key)
            values = [
                F(int(t), 18 * den)
                for t in ((q @ G[np.ix_(sites, sites)]) * q).sum(axis=1)
            ]
            mu = sum(values) / 81
            var = sum(t * t for t in values) / 81 - mu * mu
            assert mu <= (F(607, 1000) if positive else F(596655633, 10**9))
            assert max(values) < 12 and 0 <= var <= 12 * mu
            if not nx.is_connected(g.subgraph(sites[:9])):
                split[key] = (mu, var, mu - var / 1100)
        if positive:
            assert len(seen) == result["complete"] == 16
            assert len(split) == len(result["splits"]) == 7
            assert set(split) == {canonical(row["sites"]) for row in result["splits"]}
            for row in result["splits"]:
                mu, var, adjusted = split[canonical(row["sites"])]
                assert int(mu * UNIT) == row["mean"]
                assert -(-var * UNIT // 1) == row["variance_upper"]
                assert int(adjusted * UNIT) == row["adjusted"]
            near = min(t for _, _, t in split.values())
            far = F(607, 1000) * (1 - F(12, 1100))
            assert F(600235, 10**6) < near < far
            floor = near
        else:
            baseline = json.loads(
                (HERE.parent / "neutral_floor/readings.json").read_bytes()
            )
            least = min(mu for mu, _, _ in split.values())
            assert least == F(baseline["equal"]["minimum_work"])
            floor = least * (1 - F(12, 1100))
        # The uniform Hamming vector has gap 3. At most 10^-6 / 3
        # squared norm is orthogonal. Complete the square against that
        # error using the 1100 penalty independently of the search.
        retained = 1 - F(1, 3 * 10**6)
        lower = floor * retained - 1100 * (1 - retained)
        assert int(lower * UNIT) == result[name] > RESULT[name]["allowed_upper"]
