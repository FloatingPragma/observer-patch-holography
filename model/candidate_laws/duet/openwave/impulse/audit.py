"""Native prefix, free offers, next question and a settled continuation."""

from copy import deepcopy
import json
from math import prod
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.openwave.calorimeter import flight
from model.candidate_laws.duet.receipts import same
from . import flights, read

RECEIPT = Path(__file__).with_suffix(".json")


def launch(q, s, t):
    graph, _, _ = flight.apparatus()
    loads = np.ones(20, int)
    loads[0], loads[1], loads[6] = 1 + s, 1 - s, 1 + t
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[list(flights.STAR)] = [q - 1 if s else q + 1, q, q, q + 1]
    sim.energy2 = sim.total()
    p = 1.0
    if s:
        indices = (0, 0, 2, 2, 4, 4)
        row, answers = sim.compare(event(sim, (0, 1), 0), Branch(indices))
        assert row["outcome"] == "strict"
        p *= prod(a["probabilities"][i] for a, i in zip(answers, indices, strict=True))
    indices = (0, 0, 2, 4)
    row, answers = sim.compare(event(sim, (0, 6), int(t > 0)), Branch(indices))
    p *= prod(a["probabilities"][i] for a, i in zip(answers, indices, strict=True))
    assert 0 < p < 1 and row["outcome"] == "odd"
    assert sim.reserve2.tolist() == [q if i in flights.STAR else 6 for i in range(20)]
    assert sim.load.tolist() == [1 + t] + [1] * 19
    expected = np.zeros(30, int)
    expected[event(sim, (0, 1), 0).index] = -s
    expected[event(sim, (0, 6), 0).index] = t
    assert np.array_equal(sim.electric, expected)
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert np.linalg.norm(sim.hands[:, :3]) < 1e-11
    sim.budget_check()
    return sim, p


def finish(sim, t):
    _, adj, diameter = flight.apparatus()
    n = 0
    while max(abs(sim.cycles.T @ sim.electric)) > 2:
        k = int(np.argmax(abs(sim.cycles.T @ sim.electric)))
        rec, _ = sim.compare(law.Opportunity("face", k, 0), Branch((0,) * 5))
        assert rec["outcome"] == "released"
        n += 1
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(adj).T, diameter) == (
        2 if t > 0 else 1
    )
    bank = [1 << j for j in range(20)]
    for _ in range(diameter):
        bank = [
            m | bank[a] | bank[b] | bank[c]
            for m, (a, b, c) in zip(bank, adj, strict=True)
        ]
    assert min(bank) == (1 << 20) - 1
    return n


def replay(q, s, t, run):
    word, y = run
    dest, price, bill, ticks, n, _ = read.decode(q, s, t, word)
    sim, weight = launch(q, s, t)
    table = flights.settings()
    compared = 0
    for i, value in enumerate(word):
        k, mask = divmod(value, 32)
        op, homes = table[k]
        assert tuple(sim.actors(op)) == homes
        index = tuple(1 - ((mask >> j) & 1) for j in range(len(homes)))
        before = sim.reserve2.copy()
        row, answers = sim.compare(op, Branch(index))
        for h, answer in zip(homes, answers[: len(homes)], strict=True):
            assert (
                abs(answer["probabilities"][0] - flights.ready(int(before[h]))) < 1e-11
            )
            compared += 1
        if i < len(word) - 1:
            assert sim.load[0] == 1 + t and len(answers) == len(homes)
        else:
            assert sim.load[dest] == 1 + t and row["outcome"] == "odd"
            assert before[0] == price and sum(before) - sum(sim.reserve2) == 2 * bill
    # A positive branch for each possible next answer, with home 0 waiting.
    # The traveller is a product factor after the odd transfer.
    p = flights.ready(price - bill)
    for answer in (0, 1):
        hand = deepcopy(sim)
        _, check = hand.compare(
            event(hand, (0, dest), 0, "reserve"), Branch((1, answer))
        )
        assert check[1]["home"] == dest
        assert abs(check[1]["probabilities"][0] - p) < 1e-11
        releases = finish(hand, t)
    return dict(
        q2=q,
        s=s,
        t=t,
        preparation=weight,
        offers=len(word),
        checks=compared,
        questions=n,
        ticks=ticks,
        dest=dest,
        cost=bill,
        ready=p,
        observed=y,
        face_continuation=releases,
    )


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    rows = []
    for q, st, runs in read.books():
        for i, run in enumerate(runs[:4]):
            t = 1 - 2 * (i % 2)
            rows.append(replay(q, st * t, t, run))
    return dict(cases=rows, checked=sum(x["checks"] for x in rows))


if __name__ == "__main__":
    data = run()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=1) + "\n")
    assert same(data, json.loads(RECEIPT.read_text()))
    print(data["checked"])
