"""Direct oscillator, word, parity-route and bridge-account checks."""

from collections import Counter
from math import atan2, pi
import json

import networkx as nx
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_13.relocation_work import (
    measure as q,
)


def test_staging_modes():
    data = json.loads((q.HERE / "result.json").read_text())
    assert q.run() == data
    t, c, A, D, _, _ = q.m.src.prior.loc.src.chart(1)
    field = q.m.src.prior.loc.Field(c.toarray(), A, t.seams, 1)
    G = np.linalg.pinv((D @ D.T).toarray())
    Q = np.array(q.m.src.prior.Q)
    paid = 0
    for rec, previous in zip(
        data["records"],
        json.loads((q.m.HERE / "result.json").read_text())["matched"],
        strict=True,
    ):
        (a, b, x, y), pairs = q.m.LAYOUTS[rec["layout"]]
        side = rec["charge"] // 3
        for bit, r in enumerate(rec["staging"]):
            z = np.zeros(80, int)
            z[list(sum(pairs, ()))] = 1
            z[[a, b, x, y]] = [
                4 if bit else 5,
                4 if side else 5,
                5 if bit else 4,
                5 if side else 4,
            ]
            perm = np.arange(80)

            def amp(i, j, w):
                k = t.seams.index(tuple(sorted((i, j))))
                return (w if i < j else -w) * field.write[:, k]

            d = amp(a, x, bit * 3) + amp(b, y, side * 3)

            def work():
                v = Q[z]
                return v @ G @ v / 18 + 2 * field.nu @ abs(d) ** 2

            initial = work()
            scores = [0.0]
            for i, j, w in r["steps"]:
                assert Q[z[j]] - Q[z[i]] == w
                z[[i, j]] = z[[j, i]]
                perm[[i, j]] = perm[[j, i]]
                d = d * field.phase + amp(i, j, w)
                scores.append(work() - initial)
            assert max(abs(max(scores) - r["peak"]), abs(scores[-1] - r["end"])) < 1e-9
            paid += max(scores) > 1e-6
            assert set(np.flatnonzero(z == 4)) == {
                rec["path"][bit * -1],
                previous["other_upper"][bit],
            }
            assert all(perm[k] == k for pair in pairs for k in pair)
    assert paid == 7


def test_arms_and_history():
    prior = json.loads((q.m.HERE / "result.json").read_text())
    data = json.loads((q.HERE / "result.json").read_text())
    t, *_ = q.m.src.prior.loc.src.chart(1)
    g = nx.Graph(t.seams)
    for old, r in zip(prior["matched"], data["records"], strict=True):
        d = r["depth"]
        p = r["path"]
        assert (p[0], p[-1]) == tuple(old["destinations"])
        assert len(set(p)) == len(p) == 2 * d + 1
        assert (
            min(nx.shortest_path_length(g, i, j) for i in p for j in old["changed"])
            >= 3
        )
        walk = [list(zip(p[d:0:-1], p[d - 1 :: -1])), list(zip(p[d:], p[d + 1 :]))]
        outcomes = Counter()
        for k, (a, b, lost) in enumerate(r["readings"]):
            t, order = divmod(k, 2)
            z = p[d]
            trail = []
            for i, j in walk[order] + walk[1 - order]:
                assert g.has_edge(i, j)
                if z == i:
                    z = j
                trail.append(z)
            outcomes[lost, tuple(trail)] += 1
            assert (not lost) == (z == old["destinations"][t])
            assert int(z == old["comparison"][-1]) == int(b == 4)
        assert len(outcomes) == 4
        assert all(outcomes[1 - lost, w] == 1 for lost, w in outcomes)


def test_bridge_meter():
    b = json.loads((q.HERE / "result.json").read_text())["bank"]
    chart, c, _, D, *_ = q.m.src.prior.loc.src.chart(1)
    fields = []
    for i, j in ((12, 17), (16, 19)):
        charges = np.zeros(80)
        charges[b["tips"]] = 1
        charges[[i, j]] = -3
        fields.append(np.linalg.lstsq(D.toarray(), charges, rcond=None)[0])
    diff = (fields[1] ** 2 - fields[0] ** 2) / 18
    assert np.count_nonzero(abs(diff) > 1e-10) == 2
    for edge, value in zip(b["contacts"], [-0.5, 0.5], strict=True):
        j = chart.seams.index(tuple(edge))
        assert not c.getrow(j).nnz and abs(diff[j] - value) < 1e-11
    for n, cost, x, y, principal in b["levels"]:
        assert cost == n / 2
        assert abs(-6 * atan2(y, x) - principal) < 1e-10
        assert abs(cost - principal - 12 * pi * int(n > 1)) < 1e-10


def test_positive_obstruction_and_neutral_handover():
    data = json.loads((q.HERE / "result.json").read_text())
    prior = json.loads((q.m.HERE / "result.json").read_text())
    t, *_ = q.m.src.prior.loc.src.chart(1)
    g = nx.Graph(t.seams)
    for old, r in zip(prior["matched"], data["records"], strict=True):
        (a, b, x, y), pairs = q.m.LAYOUTS[r["layout"]]
        f = set(sum(pairs, ()))
        shell = {v for v in g if v not in f and f.intersection(g[v])}
        assert sorted(shell) == r["neighbours"]
        for bit in (0, 1):
            lower = {(a, x)[bit], b if not r["charge"] else y}
            assert not g.subgraph(shell - lower).number_of_edges()
            if r["charge"]:
                assert not r["replacements"]
                continue
            moves = r["replacements"][bit]
            before, after = moves["depart"]
            u = moves["spare"]
            assert (
                before == old["destinations"][bit] and u[0] == old["other_upper"][bit]
            )
            assert nx.is_simple_path(g, u) and g.has_edge(before, after)
            assert len({before, after, *u[-2:]}) == 4
            assert (set(u[:-1]) | {after}).isdisjoint(shell | f)
            for occupant in [before, u[-1]]:
                assert occupant in shell - lower
                assert all(
                    any(k in g[p] or k in g[q0] for k in lower | {occupant})
                    for p, q0 in pairs
                )
