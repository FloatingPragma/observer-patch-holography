"""Fresh native trials of the charge-matched probe, including every failed shot."""

import json
from pathlib import Path
import sys
import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import event, pair_branches
from model.candidate_laws.duet.receipts import same
from . import silent

OUT = Path(__file__).with_suffix(".json")
COUNT = 1024
SEED = 202612220307


def prediction(s, graph):
    sim, _, _ = silent.start(s, -1, 0, graph)

    def ready(i, hand):
        levels = sim.store_levels(i)
        return float(abs(hand) ** 2 @ sim.readiness_amplitudes(levels)[0])

    probes = ready(0, sim.hands[0]) * ready(10, sim.hands[10])
    branches, _ = pair_branches(sim, event(sim, (6, 15), 0))
    ray = np.kron(sim.hands[6], sim.hands[15])
    sim.reserve2[[6, 15]] = 7
    parents = total = 0.0
    for key, k in branches.items():
        if key[:2] == (0, 0):
            p = float(np.linalg.norm(k @ ray) ** 2)
            total += p
            parents += (
                p
                * ready(6, law.basis(6)[:, key[-2]])
                * ready(15, law.basis(15)[:, key[-1]])
            )
    row = next(
        a
        for a in json.loads(silent.OUT.read_text())["panels"]
        if a["s"] == s and a["t"] == -1
    )
    hit = probes * (parents / total) * row["approved"]
    tags = row["tags"][0]
    return dict(
        clean=hit,
        mean=hit * (tags[0] - tags[3]),
        probabilities=[hit * p for p in tags] + [1 - hit],
    )


def observe(rng, graph, s):
    sim, writers, _ = silent.start(s, -1, 0, graph)
    waits = 0

    def obtain(op, target):
        nonlocal waits
        while True:
            rec, replies = sim.compare(op, rng)
            if rec["outcome"] == "waiting":
                waits += 1
            else:
                assert rec["outcome"] == target
                return replies

    for j in writers:
        obtain(law.Opportunity("load", int(j), 0), "strict")
    assert not (sim.cycles.T @ sim.electric).any()
    previous = waits
    obtain(event(sim, (0, 6), 0), "odd")
    obtain(event(sim, (10, 15), 1), "odd")
    answers = obtain(event(sim, (6, 15), 0), "strict")
    assert answers[4]["kind"] == "phase" and answers[4]["home"] == 6
    assert (sim.load == 1).all()
    while max(abs(sim.cycles.T @ sim.electric)) > 2:
        sim.compare(law.proposal(rng, sim), rng)
    sim.check()
    return int(answers[4]["answer"]) if waits == previous else 5


def sample(seed):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    panels = []
    for s in (1, -1):
        target = prediction(s, graph)
        rng = np.random.default_rng([seed, int(s < 0)])
        tags = np.bincount([observe(rng, graph, s) for _ in range(COUNT)], minlength=6)
        mean = (tags[0] - tags[3]) / COUNT
        error = float(np.sqrt(((tags[0] + tags[3]) / COUNT - mean**2) / (COUNT - 1)))
        panels.append(
            dict(s=s, target=target, counts=tags.tolist(), mean=float(mean), se=error)
        )
    return dict(seed=seed, each=COUNT, panels=panels)


def collect():
    return dict(first=sample(SEED),repeat=sample(SEED+1))


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result)
