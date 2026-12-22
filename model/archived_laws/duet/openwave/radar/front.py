"""Earliest successful neutral echoes on the funded separation histories."""

from collections import Counter
from copy import deepcopy
import json

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from .. import separation_work as sep
from . import cone, forced, generate

ANCHOR = sep.ANCHOR
P, Q = generate.P, generate.Q
SLOTS = Counter(generate.table()[0])


def close(a, b):
    # Some first coefficients are smaller than 10^-18.
    np.testing.assert_allclose(a, b, rtol=2e-12, atol=0)


def payment_weights(graph):
    """Check all ordinary reserve settings and the holder's clock in lottery slots."""
    sim = generate.opening(0)
    n = sim.mesh.n
    for port in set(sim.mesh.port):
        for sign in (-1, 1):
            turn = law.pulse(port, sign * np.pi / 6)
            assert np.max(abs(turn[:3, 3:])) < 1e-12
    moves = np.zeros((n, n))
    marks = np.zeros(n)
    for x in range(n):
        sim.reserve2[:] = law.MINIMUM2
        sim.reserve2[x] += 1
        rates = np.array([Q if i == x else P for i in range(n)])
        for i in range(n):
            p, _ = sim.readiness_amplitudes(sim.store_levels(i))
            close(p[3:], rates[i])
        for op, w in SLOTS.items():
            homes = sim.actors(op)
            if x in homes:
                marks[x] += w * rates[x]
            if op.kind != "reserve":
                continue
            row = sim.apply(op)
            if row["outcome"] == "transferred":
                a, b = homes[op.choice], homes[1 - op.choice]
                assert a == x and sim.reserve2[b] == law.MINIMUM2 + 1
                moves[x, b] += w * rates[a] * rates[b]
                sim.reserve2[b] -= 1
                sim.reserve2[x] += 1
            else:
                assert row["outcome"] == "empty_reserve"
    adj = (moves > 0).astype(int)
    assert np.array_equal(adj, 3 * np.eye(n) - graph[1] @ graph[1].T)
    close(moves, adj * (2 * P * Q))
    close(marks, 165 * Q)
    return adj, moves, marks


def kernel(sim, c, stops, moves, marks):
    """A step ends on the next holder-ready answer or an earlier interruption."""
    assert np.max(abs(sim.hands[:, :3])) < 1e-12
    assert np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    kill = np.zeros(sim.mesh.n)
    remote = np.zeros_like(kill)
    for edge, bit in stops:
        op = law.Opportunity("load", edge, bit)
        homes = sim.actors(op)
        assert c in homes and SLOTS[op] == 13
        for x in range(sim.mesh.n):
            rate = SLOTS[op] * P * (Q if x in homes else P)
            kill[x] += rate
            if x not in homes:
                remote[x] += rate
    total = marks + remote
    stay = total - kill - moves.sum(axis=1)
    assert np.all(stay > 0)
    transition = (moves + np.diag(stay)) / total[:, None]
    close(transition.sum(axis=1) + kill / total, 1)
    return transition


def first_hit(step, c):
    """Keep all paths, including visits to c before the first receipt at 6."""
    mass = np.zeros((2, len(step)))
    mass[0, c] = 1
    hits = []
    for _ in range(2 * len(step)):
        mass = mass @ step
        mass[1, ANCHOR] += mass[0, ANCHOR]
        mass[0, ANCHOR] = 0
        hits.append(mass[1, c])
        mass[1, c] = 0
    index = next(i for i, p in enumerate(hits) if p > 0)
    assert all(p == 0 for p in hits[:index]) and hits[index + 1] > 0
    return index + 1, float(hits[index]), float(hits[index + 1])


def hit_probability(step, x, y):
    system = np.eye(len(step)) - step
    system[y] = 0
    system[y, y] = 1
    return float(np.linalg.solve(system, np.eye(len(step))[y])[x])


def settled_witness(live, k, adj, ticks):
    """A positive continuation for the first two supported clock counts."""
    c = sep.ROUTE[k]
    word = list(reversed((ANCHOR, *sep.ROUTE[: k + 1])))
    word += word[-2::-1]
    edges = list(zip(word, word[1:]))
    assert len(edges) == ticks and all(adj[x, y] for x, y in edges)
    assert sum(c in edge for edge in edges) == 2
    neighbors = [np.flatnonzero(v).tolist() for v in adj]
    delivery = law.sphere._flood(neighbors)
    assert delivery["complete_receivers"] == len(adj)
    for extra in (0, 1):
        sim = deepcopy(live)
        # An empty incoming offer can cost the holder one extra ready tick.
        attempts = ([(word[1], c)] if extra else []) + edges
        holder = c
        paid = age = 0
        for a, b in attempts:
            op = event(sim, sorted((a, b)), int(a > b), "reserve")
            assert holder in sim.actors(op) and sim.reserve2[holder] == 7
            record, chance = sep.branch(sim, op, (0, 0))
            close(chance, P * Q)
            age += 1
            if record["outcome"] == "transferred":
                assert holder == a
                holder = b
                paid += 1
            else:
                assert record["outcome"] == "empty_reserve" and age == extra
        assert age == ticks + extra and paid == ticks and holder == c
        for i in range(k, 0, -1):
            sep.charged_move(sim, sep.ROUTE[i], sep.ROUTE[i - 1], -1)
        assert not sim.electric.any()
        row, _ = sim.compare(event(sim, [0, ANCHOR], 0), Branch((0, 0)))
        assert row["outcome"] == "strict" and np.all(sim.load == 1)
        assert max(abs(sim.cycles.T @ sim.electric)) <= 2
        assert (
            law.sphere._consent(
                sim.load, np.array(neighbors).T, delivery["latest_seal_version"]
            )
            == 0
        )


def row(graph, distance, adj, moves, marks, k, sign, previous):
    c = sep.ROUTE[k]
    # Includes the native word c to 6 and back and the signed refund.
    live, tag = sep.witness(graph, k, sign)
    stops = sep.movement_settings(live, c, 2 if k == 0 else 1)
    pair = {c, sep.ROUTE[k - 1] if k else ANCHOR}
    assert all(set(live.mesh.pair[e]) == pair for e, _ in stops)
    step = kernel(live, c, stops, moves, marks)
    ticks, first, following = first_hit(step, c)
    hit = hit_probability(step, c, ANCHOR) * hit_probability(step, ANCHOR, c)
    close(hit, previous["live"]["hit"])
    close(tag["launch_match"], previous["tagged"]["launch_match"])

    d = int(distance[c, ANCHOR])
    assert ticks == 2 * d
    paths = int(np.linalg.matrix_power(adj, d)[c, ANCHOR])
    # Closed form with remote interruptions only. On an earliest success
    # there is no holder tick left over for staying in place.
    outside = np.array([x not in pair for x in range(len(adj))])
    hop = (2 * P * Q) / (165 * Q + 13 * len(stops) * P**2 * outside)
    shortest = np.linalg.matrix_power(hop[:, None] * adj, d)
    close(first, shortest[c, ANCHOR] * shortest[ANCHOR, c])
    blank = paths**2 * (2 * P / 165) ** ticks
    for opposite in [False, True] if k else [False]:
        control = sep.blank(graph, c, sign, opposite)
        none = sep.movement_settings(control, c, 0)
        count, value, _ = first_hit(kernel(control, c, none, moves, marks), c)
        assert count == ticks
        close(value, blank)
    if k:
        assert first < blank
    else:
        close(first, blank)

    # Compare the clock result with the separating bills only after timing.
    initial = sep.preparation(graph, k, sign)
    debit = int(initial.reserve2.sum() - live.reserve2.sum())
    potential = sign * distance[ANCHOR]
    slope = potential @ graph[1]
    assert max(abs(slope)) == 1
    assert np.array_equal(graph[1] @ live.electric, live.load - initial.load)
    assert slope @ live.electric == live.electric @ live.electric == d - 1
    assert debit == ticks - 2 == 2 * k
    settled_witness(live, k, adj, ticks)
    assert tag["refund_word_answers"] > 0
    close(tag["one_probe_word_answers"], (P * Q) ** ticks)
    return dict(
        home=c,
        ticks=ticks,
        contact_distance=d,
        work=debit // 2,
        geodesics=paths,
        launch=tag["launch_match"],
        live=first,
        blank=blank,
        per_opening=first * tag["launch_match"],
        next=following,
        hit=hit,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    adj, moves, marks = payment_weights(graph)
    recovered = forced.verify()["neighbours"]
    assert recovered == [np.flatnonzero(v).tolist() for v in adj]
    distance = cone.distances(adj)
    archive = json.loads(sep.RECEIPT.read_text())
    assert archive["anchor"] == ANCHOR
    rows = []
    for k, old in enumerate(archive["rows"]):
        assert old["home"] == sep.ROUTE[k] and old["refund"] == -k
        trials = [
            row(graph, distance, adj, moves, marks, k, p["sign"], p)
            for p in old["signs"]
        ]
        assert [p["sign"] for p in old["signs"]] == [1, -1]
        for key in trials[0]:
            close(trials[0][key], trials[1][key])
        rows.append(trials[0])
    assert [r["ticks"] for r in rows] == [2, 4, 6, 8, 10]
    assert [r["geodesics"] for r in rows] == [1, 1, 1, 2, 6]
    return dict(anchor=ANCHOR, rows=rows)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
