"""Check the reduced free-stop instrument on the complete twenty-home law."""

from copy import copy
from itertools import product
from math import comb

import numpy as np
from flint import ctx

from . import free_stop as fs, stop_pencil as pencil
from ... import candidate as law
from ...quantum.instrument import Branch, event


def fork(sim):
    """Branch only the mutable readings. Geometry and initial data stay fixed."""
    other = copy(sim)
    for name in ("hands", "reserve2", "electric", "load"):
        setattr(other, name, getattr(sim, name).copy())
    return other


def census(sim, end):
    """All choices in the free lottery. Only the two exits can turn the holder."""
    tally = dict(origin=0, touch=0, load=0, half=0, strict=0)
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    assert sim.cycles.shape == (30, 12)
    assert len(sim.mesh.pair) == 30
    assert set(sim.face_homes[10]) == {3, 4, 7, 8, 17}
    for op, indexes, choices, weight in (
        ("load", 30, 2, 13),
        ("reserve", 30, 2, 2),
        ("face", 12, 5, 5),
    ):
        for i, j in product(range(indexes), range(choices)):
            query = law.Opportunity(op, i, j)
            homes = sim.actors(query)
            if set(homes) & {0, 4}:
                tally["origin"] += weight
            if 4 in homes:
                tally["touch"] += weight
            post = fork(sim).apply(query)["outcome"]
            if post in ("odd", "strict", "transferred"):
                if post == "odd":
                    assert tuple(homes) == (0, 4)
                    tally["load"] += weight
                elif post == "strict":
                    assert set(homes) == {4, end}
                    tally["strict"] += weight
                else:
                    assert homes[j] == 4
                    tally["half"] += weight
            else:
                assert post in (
                    "insufficient_reserve",
                    "stable",
                    "quiet",
                    "empty_reserve",
                )
    assert tally == dict(
        origin=250, touch=165, load=26, half=6 * int(sim.reserve2[4] > 6), strict=26
    )
    return tally


def first(q, sign, end):
    sim, op = fs.launch(q, sign, end)
    assert sim.mesh.port[op.index] == 5
    before = fork(sim)
    # Prior to the common first question no disjoint comparison can alter
    # the loads, reserves or writings. Quiet turns preserve other upper hands.
    for i, pair in enumerate(before.mesh.pair):
        if not set(pair) & {0, 4}:
            assert min(before.reserve2[pair]) == max(before.reserve2[pair]) == 6
            if end in pair:
                assert min(min(before.load_branch(i, b)[3:]) for b in (0, 1)) < 6
    masses = []
    for work in range(3):
        current, r = fs.started(q, sign, end, work)
        masses.append(
            np.prod(
                [u["probabilities"][j] for u, j in zip(r, (0, 0, work, 4), strict=True)]
            )
        )
        if work:
            assert abs(np.vdot(current.hands[4], sim.hands[4])) > 1 - 1e-13
        sim = current
    assert np.all(sim.reserve2[np.arange(20) != 4] == 6)
    assert np.array_equal(sim.mesh.pair[op.index], [0, 4])
    assert abs(abs(sim.hands[4, 0]) ** 2 - 0.93569219381653) < 1e-13
    return sim, float(sum(masses) * 13 / 250)


def check_word(start, end, k, w, j, table):
    """One representative order per cell. Include partner refusals and all work answers."""
    sim = fork(start)
    seq = law.Opportunity("face", 10, 0)
    mass = 1.0
    assert sim.actors(seq)[1] == 4
    for wait in [1] * w + [0] * (k - 1):
        row, reply = sim.compare(seq, Branch((1, wait, 0, 0, 0)))
        assert row["outcome"] == "waiting"
        mass *= reply[1]["probabilities"][wait]
    op = event(sim, sorted([4, end]), j)
    pos = int(end == 3)
    assert sim.mesh.port[op.index] == (0 if end == 7 else 1)
    q = sim.reserve2[4]
    ground = 0.0
    next_ready = 0.0
    total = 0.0
    for work in range(3):
        probe = fork(sim)
        marks = [0, 0, 2, 2]
        marks[3 - pos] = work
        row, reply = probe.compare(op, Branch(marks))
        assert row["outcome"] == "strict"
        assert probe.reserve2[4] == 7 and probe.reserve2[end] == q + 1
        assert (
            np.all(probe.load == 1)
            and np.max(abs(probe.cycles.T @ probe.electric)) <= 2
        )
        assert reply[1 - pos]["home"] == end
        assert reply[3 - pos]["kind"] == "work" and reply[5 - pos]["kind"] == "phase"
        # Before strict the hand at end is upper and that at 4 is lower.
        # The joint correction is scalar. The other work reader factors out.
        assert abs(reply[1 - pos]["probabilities"][0] - float(table["d"])) < 1e-13
        tag_probs = np.array(reply[5 - pos]["probabilities"])
        prob = reply[3 - pos]["probabilities"][work]
        total += prob
        ground += prob * sum(tag_probs[[0, 3]])
        for t in range(4):
            if tag_probs[t] < 1e-26:
                continue
            variant = fork(sim)
            answers = marks + [4, 4]
            answers[5 - pos] = t
            _, actual = variant.compare(op, Branch(answers))
            assert actual[5 - pos]["home"] == end
            _, later = variant.compare(op, Branch((1, 1)))
            assert (
                abs(later[pos]["probabilities"][0] - float(table["calibration"]))
                < 1e-13
            )
            next_ready += prob * tag_probs[t] * later[1 - pos]["probabilities"][0]
    assert abs(total - 1) < 1e-13
    mass *= reply[pos]["probabilities"][0]
    factor = (
        comb(k + w - 1, w) * (1 - float(table["h"])) ** (k - 1) * float(table["strict"])
    )
    for col, val in [("total", 1), ("ground", ground), ("next", next_ready)]:
        direct = float(table[col][k, w, j]) / factor
        assert abs(val * mass - direct) < 1e-13


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    starts = []
    words = 0
    with ctx.workprec(pencil.BITS):
        for q, sign, end in product(pencil.PRICES, (-1, 1), (7, 3)):
            sim, p = first(q, sign, end)
            counts = census(sim, end)
            table = pencil.table(q, sign, end)
            assert (
                abs(
                    float(table["h"])
                    - float(table["d"])
                    * (counts["load"] + counts["strict"] + counts["half"])
                    / counts["touch"]
                )
                < 1e-14
            )
            for k, w, j in table["total"]:
                check_word(sim, end, k, w, j, table)
                words += 1
            starts.append([q, sign, end, p])
    graph, adj, bound = fs.flight.apparatus()
    assert law.sphere._consent(np.ones(graph[0].n, int), np.array(adj).T, bound) == 0
    reach = [1 << i for i in range(20)]
    for _ in range(bound):
        reach = [
            m | reach[a] | reach[b] | reach[c]
            for m, (a, b, c) in zip(reach, adj, strict=True)
        ]
    assert set(reach) == {(1 << 20) - 1}
    return dict(
        min_start=min(x[-1] for x in starts),
        max_start=max(x[-1] for x in starts),
        words=words,
        delivery=bound,
    )


if __name__ == "__main__":
    print(verify())
