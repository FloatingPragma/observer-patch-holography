"""Which electric comparisons can read the orientation of a recurring circuit?"""

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import remaining_pair, second_meeting, split_release

RECEIPT = Path(__file__).with_suffix(".json")


def reverse(x):
    v, d, e, cost = x
    return d, v, tuple(-i for i in e), cost


def side(start, edges, omit=None):
    """Component reached from start with one optional undirected edge deleted."""
    found, queue = {start}, [start]
    for i in queue:
        for k, (u, v) in edges.items():
            if k != omit and i in (u, v):
                j = u + v - i
                if j not in found:
                    found.add(j)
                    queue.append(j)
    return found


def geometry(graph, c, d):
    live = remaining_pair.component(graph, c, d)
    pairs = graph[0].pair.tolist()
    adj, faces = remaining_pair.layout(graph)
    moves = [{}, {}]
    sites = [{x[z][0] for x in live} for z in (0, 1)]
    releases = {}
    for x in live:
        successors = set(second_meeting.successors(adj, faces, x, 1))
        assert {reverse(y) for y in successors} == set(
            second_meeting.successors(adj, faces, reverse(x), 1)
        )
        for y in successors:
            assert y in live
            if x[:2] == y[:2]:
                (f,) = np.flatnonzero(abs(graph[2].T @ x[2]) == 3)
                sign = int(np.sign(graph[2][:, f] @ x[2]))
                assert sign not in releases
                releases[sign] = (int(f), x, y)
            else:
                z = int(x[0] == y[0])
                i, j = x[z][0], y[z][0]
                k = adj[i][j][0]
                moves[z][k] = pairs[k]
    assert moves[0].keys().isdisjoint(moves[1])
    baseline = np.eye(30, dtype=int)[adj[0][1][0]]
    cycle, active = set(), None
    for z, start in enumerate((c, d)):
        edges = moves[z]
        assert side(start, edges) == sites[z]
        bridges = 0
        for k, (i, j) in edges.items():
            right = side(j, edges, k)
            if i in right:
                cycle.add(k)
                assert active in (None, z)
                active = z
                continue
            bridges += 1
            for x in live:
                flux = int(x[z][0] in right) - int(start in right)
                assert x[2][k] == baseline[k] + (1 - 2 * z) * flux
        assert len(edges) - len(sites[z]) + 1 == int(len(edges) > bridges)
    face = None
    if releases:
        assert set(releases) == {-1, 1} and active is not None
        face = releases[1][0]
        assert releases[-1][0] == face
        assert cycle == set(np.flatnonzero(graph[2][:, face]))
        line = graph[2][:, face]
        neighbors = graph[2].T @ line
        assert sorted(abs(neighbors)) == 6 * [0] + 5 * [1] + [5]
        for s, (_, x, y) in releases.items():
            assert x[3] == 3 and y[3] == 2
            assert np.array_equal(np.asarray(x[2]) - y[2], s * line)
            assert not any(np.asarray(x[2])[line == 0])
        for s, t in product((-1, 1), repeat=2):
            flow = np.asarray(releases[t][1][2]) - releases[s][2][2]
            if s == t:
                assert np.array_equal(flow, s * graph[2][:, face])
            else:
                assert sum(abs(flow)) == 1 and set(np.flatnonzero(flow)) <= cycle
    else:
        assert not cycle
    # At a named edge, the two local loads specify the signed label
    # whenever they differ. Equal loads can mask a static trail.
    by_load = defaultdict(set)
    for k, (i, j) in enumerate(pairs):
        if k in cycle:
            continue
        for (a,), (b,), field, _ in live:
            if k not in moves[0] and k not in moves[1]:
                assert field[k] == baseline[k]
            left = 1 + (i == b) - (i == a)
            right = 1 + (j == b) - (j == a)
            by_load[k, left, right].add(field[k])
    assert all(len(v) == 1 for (_, left, right), v in by_load.items() if left != right)
    return dict(
        c=c,
        d=d,
        face=face,
        carrier=None if active is None else ("vacancy", "double")[active],
        moving_edges=[len(s) for s in moves],
        unequal_comparisons=sum(left != right for _, left, right in by_load),
        ambiguous_quiet_edges=sorted(
            pairs[k] for (k, _, _), v in by_load.items() if len(v) > 1
        ),
    )


def ring_control(sim):
    """A single missed readiness answer on face 0 changes a subsequent edge bill."""
    payee = sim.face_homes[0].index(3)
    face = law.Opportunity("face", 0, payee)
    move = event(sim, (0, 4), int(sim.load[0] == 0))
    rows = []
    for wait in (1, 0):
        run = deepcopy(sim)
        mask = [0] * 5
        mask[payee] = wait
        rec, _ = run.compare(face, Branch(mask))
        assert rec["outcome"] == ("waiting" if wait else "released")
        before = run.snapshot(move)
        assert before["reserve2"] == [6, 6]
        e = before["electric"][0]
        cost = run.load_branch(move.index, move.choice)[2] ** 2 - e**2
        assert cost == 1 - 2 * wait
        hold = split_release.accept(deepcopy(run), event(run, (0, 4), 1 - move.choice))
        hit, readings = run.compare(move, Branch((0, 0)))
        assert (
            hold["outcome"]
            == hit["outcome"]
            == ("odd" if wait else "insufficient_reserve")
        )
        assert hit["after"]["reserve2"] == [6 + wait] * 2
        rows.append(
            dict(
                face=rec["outcome"],
                incoming=before,
                offered_field_cost=cost,
                result=hit["outcome"],
                after=hit["after"],
                both_ready=prod(r["probabilities"][0] for r in readings[:2]),
            )
        )
    assert abs(rows[0]["both_ready"] - rows[1]["both_ready"]) < 1e-13
    return rows


def fund(sim, i, j):
    """Route spare halves around face 0 until both endpoints can pay."""
    targets = np.full(5, 6)
    targets[[i, j]] = 7
    for home in (i, j):
        if sim.reserve2[home] < 7:
            source = next(k for k in range(5) if sim.reserve2[k] > targets[k])
            while source != home:
                peer = (source + 1) % 5
                assert split_release.send(sim, source, peer)
                source = peer
    assert min(sim.reserve2[[i, j]]) >= 7


def circuit(sim, sign):
    """Consecutive equal signs, bracketed by readings on a second face."""
    shared = law.Opportunity("face", 1, 0)
    assert sim.actors(shared) == (1, 2, 5, 9, 19)
    edges = sim.face_edges[1]
    weights = sim.cycles[edges, 1]
    crossing = sim.cycles[:, 0] * sim.cycles[:, 1]
    assert np.flatnonzero(crossing).tolist() == [event(sim, (1, 2), 0).index]
    assert sum(crossing) == 1
    contrasts = []

    def bracket():
        for after in (False, True):
            if after:
                assert split_release.release(sim, 0) == 3 * sign
            # The signed word is in the incoming common report even on a wait.
            row, _ = sim.compare(shared, Branch((1,) * 5))
            word = row["before"]
            assert row["outcome"] == "waiting" and word["load"] == [1] * 5
            assert word["reserve2"] == [6] * 5
            contrasts.append(int(weights @ word["electric"]))
        assert contrasts[-1] - contrasts[-2] == -sign

    bracket()
    path = [0, 1, 2, 3, 4, 0] if sign > 0 else [4, 3, 2, 1, 0, 4]
    costs = []
    for src, dst in zip(path, path[1:]):
        op = event(sim, sorted((src, dst)), int(src < dst))
        e = int(sim.electric[op.index])
        cost = 1 + 2 * e * (2 * op.choice - 1)
        if cost > 0:
            fund(sim, src, dst)
        assert sim.load[src] == 0
        row = split_release.accept(sim, op)
        assert row["outcome"] == "odd" and sim.load[dst] == 0
        assert row["after"]["electric"][0] ** 2 - e**2 == cost
        costs.append(cost)
    assert sum(costs) == 1
    bracket()
    return dict(sign=sign, vacancy_path=path, move_costs=costs, face_1_at_19=contrasts)


def off_ring(sim):
    """Route the second payment to 10 and 11, then move the double out and back."""
    histories = {"10": [], "11": []}
    payments = []
    for i, j in [(0, 6), (6, 15), (15, 10)] * 2 + [(10, 11)]:
        op = event(sim, sorted((i, j)), int(i > j), "reserve")
        row = split_release.accept(sim, op)
        assert row["outcome"] == "transferred"
        if 10 in (i, j):
            payments.append(row)
            for k in (i, j):
                if str(k) in histories:
                    histories[str(k)].append(int(sim.reserve2[k]))
    rows = []
    for bit in (0, 1):
        op = event(sim, (10, 11), bit)
        incoming = np.kron(*sim.hands[[10, 11]])
        branches, classical = pair_branches(sim, op)
        probs = {
            key: float(np.linalg.norm(K @ incoming) ** 2) for key, K in branches.items()
        }
        assert len(probs) == 18 and abs(sum(probs.values()) - 1) < 1e-12
        draw = Branch((0, 0))
        rec, answers = sim.compare(op, draw)
        assert (
            all(rec[k] == v for k, v in classical.items()) and rec["outcome"] == "odd"
        )
        chosen = tuple(draw.indices)
        check = prod(
            a["probabilities"][b] for a, b in zip(answers, chosen, strict=True)
        )
        assert abs(probs[chosen] - check) < 1e-12
        e = rec["before"]["electric"][0]
        cost = rec["after"]["electric"][0] ** 2 - e**2
        assert cost == 1 - 2 * bit
        for h in (10, 11):
            histories[str(h)].append(int(sim.reserve2[h]))
        rows.append(
            dict(
                before=rec["before"],
                after=rec["after"],
                bill=cost,
                chosen=list(chosen),
                both_ready=sum(p for k, p in probs.items() if k[:2] == (0, 0)),
                branches=[dict(outcome=list(k), p=v) for k, v in sorted(probs.items())],
            )
        )
    assert histories == {"10": [7, 8, 7, 6, 7], "11": [7, 6, 7]}
    return dict(prices2=histories, local_payments=payments, contacts=rows)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    data = remaining_pair.collect()
    cases = [geometry(graph, r["c"], r["d"]) for r in data["cases"]]
    adj, faces = remaining_pair.layout(graph)
    dist = second_meeting.distances(adj)
    for row in cases:
        c, d = row["c"], row["d"]
        predicted = set()
        for f, boundary in enumerate(faces):
            sites = {i for k, _ in boundary for i in graph[0].pair[k]}
            if {0, 1, c} <= sites and dist[c][1] <= 2:
                predicted.add((f, "vacancy"))
            if {0, 1, d} <= sites and dist[0][d] <= 2:
                predicted.add((f, "double"))
        assert predicted == (
            {(row["face"], row["carrier"])} if row["carrier"] else set()
        )
    by_type = Counter((r["face"], r["carrier"]) for r in cases)
    assert by_type.pop((None, None)) == 32
    assert by_type == {(f, z): 4 for f in (0, 5) for z in ("vacancy", "double")}
    counts = dict(
        openings=len(cases),
        post_ledgers=data["post_ledgers"],
        two_trees=sum(r["face"] is None for r in cases),
        one_cycle=sum(by_type.values()),
        face0=sum(r["face"] == 0 for r in cases),
        face5=sum(r["face"] == 5 for r in cases),
        vacancy=sum(r["carrier"] == "vacancy" for r in cases),
        double=sum(r["carrier"] == "double" for r in cases),
        unequal_comparisons=sum(r["unequal_comparisons"] for r in cases),
    )
    assert counts["unequal_comparisons"] == 2782
    trials = []
    probes = []
    for s, sim in zip((1, -1), split_release.examples(), strict=True):
        control = ring_control(sim)
        trial = circuit(sim, s)
        trial["ring_control"] = control
        trials.append(trial)
        probes.append(off_ring(sim))
    assert same(*probes)
    return dict(counts=counts, cases=cases, circuits=trials, common_probe=probes[0])


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Bridge field comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify()["counts"], indent=2))
