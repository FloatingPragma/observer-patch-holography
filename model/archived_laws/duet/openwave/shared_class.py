"""Finite agreement using shared prices and ready answers after cancellation."""

from copy import deepcopy
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import two_clocks

RECEIPT = Path(__file__).with_suffix(".json")
N = 1024
PLAN = [(4, 202622051), (3, 202622052), (3, 202622053)]


def calibrate():
    out = []
    for q in (3, 3.5, 4):
        t = exp(law.BETA * (1 - q))
        d = exp(law.BETA * (law.GAMMA - q))
        assert 0 < t < d < 1
        out.append(
            dict(
                price=q,
                triplet_ceiling=t,
                upper=d,
                logs=[log((1 - d) / (1 - t)), log(d / t)],
                affinity=sqrt(t * d) + sqrt((1 - t) * (1 - d)),
            )
        )
    return out


def read(journal, table):
    """One observer receives only (incoming surplus at 1, answer at 1)."""
    assert len(journal) == N
    counts = np.zeros((3, 2), int)
    for k, ready in journal:
        counts[k, ready] += 1
    score = float(np.sum(counts * np.array([v["logs"] for v in table])))
    return dict(
        wait_ready=counts.tolist(), log_ratio=score, decision="D" if score > 0 else "T"
    )


def sample(graph, source, seed, table, *, tag_control=False):
    sim = two_clocks.opening(graph, source)
    rng = np.random.default_rng(seed)
    journals = {2: [], 5: []}
    ticks = {2: 0, 5: 0}
    ends = {}
    launch = None
    while len(ends) < 2:
        op = law.proposal(rng, sim)
        actors = list(sim.actors(op))
        if tag_control and launch is None and actors == [0, 1] and op.kind == "load":
            before = deepcopy(sim)
        row, answers = sim.compare(op, rng)
        for home in journals:
            if home in actors:
                ticks[home] += int(answers[actors.index(home)]["answer"] == "ready")
        if launch is None:
            if row["outcome"] == "strict":
                assert actors == [0, 1] and answers[-1]["home"] == 1
                assert answers[-1]["kind"] == "phase" and np.all(sim.load == 1)
                if tag_control:
                    # The ordinary path above consumed its usual draws. Branch
                    # at the final tag, retaining the subsequent random stream.
                    assert answers[-1]["answer"] == 3
                    assert answers[-1]["probabilities"][4] > 0.93
                    picks = [*answers[:-1], {"answer": 4}]
                    sim = before
                    other, replay = sim.compare(op, recorded_choices=picks)
                    assert other == row and replay[:-1] == answers[:-1]
                    answers = replay
                launch = int(answers[-1]["answer"])
            continue
        if 1 not in actors:
            continue
        position = actors.index(1)
        n = int(row["before"]["reserve2"][position]) - 6
        answer = answers[position]
        assert answer["home"] == 1 and answer["kind"] == "readiness"
        for home, entries in journals.items():
            if home in actors and home not in ends:
                entries.append((n, int(answer["answer"] == "ready")))
                if len(entries) == N:
                    ends[home] = ticks[home]
    witnesses = [
        dict(home=j, own_tick=ends[j], **read(journals[j], table)) for j in journals
    ]
    return dict(source=source, seed=seed, tag_at_one=launch, witnesses=witnesses)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    table = calibrate()
    graph = law.graph()
    trials = [sample(graph, x, seed, table) for x, seed in PLAN]
    control = sample(graph, *PLAN[0], table, tag_control=True)
    miss = max(row["affinity"] for row in table) ** N
    return dict(
        questions=N,
        per_witness=miss,
        disagreement=2 * miss,
        table=table,
        trials=trials,
        conditioned=control,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("The finite joint records changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
