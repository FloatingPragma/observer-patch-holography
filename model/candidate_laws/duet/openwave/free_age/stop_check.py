"""A small unconditional replication using the full lottery and both native meters."""

from collections import Counter
from itertools import product
import json
from pathlib import Path

import numpy as np

from ... import candidate as law
from . import free_stop as fs
from .stop_native import fork

RECORD = Path(__file__).with_suffix(".jsonl")
N = 2048


def trial(initial, target, rng, stages):
    sim = fork(initial)
    while True:
        op = law.proposal(rng, sim)
        homes = sim.actors(op)
        row, ans = sim.compare(op, rng)
        if 0 in homes or 4 in homes:
            if op == target:
                stages["address"] += 1
                if row["outcome"] == "odd":
                    stages["approved"] += 1
                    assert abs(ans[-1]["probabilities"][4] - 0.9814851662) < 1e-9
                    if ans[-1]["answer"] == 4:
                        stages["started"] += 1
            if op != target or row["outcome"] != "odd" or ans[-1]["answer"] != 4:
                return "other", []
            break
    k = w = 0
    while True:
        op = law.proposal(rng, sim)
        homes = sim.actors(op)
        row, ans = sim.compare(op, rng)
        if 4 not in homes:
            assert row["outcome"] in (
                "quiet",
                "stable",
                "waiting",
                "empty_reserve",
                "insufficient_reserve",
            )
            continue
        if ans[list(homes).index(4)]["answer"] == "ready":
            k += 1
        else:
            w += 1
        outcome = row["outcome"]
        if outcome == "transferred":
            assert homes[op.choice] == 4
            return "payment", [k, w]
        if outcome == "odd":
            assert tuple(homes) == (0, 4)
            return "load", [k, w, op.choice]
        if outcome == "strict":
            assert tuple(homes) == (4, 7) and ans[-1]["home"] == 7
            assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) <= 2
            info = [k, w, op.choice, ans[-1]["answer"]]
            break
    while True:
        op = law.proposal(rng, sim)
        homes = sim.actors(op)
        _, ans = sim.compare(op, rng)
        if 7 in homes:
            return "strict", info + [
                int(ans[list(homes).index(7)]["answer"] == "ready")
            ]


def run():
    panels = []
    for q, s in product((3, 19), (-1, 1)):
        initial, op = fs.launch(q, s)
        counts = Counter()
        stages = Counter()
        detail = []
        for i in range(N):
            outcome, marks = trial(
                initial, op, np.random.default_rng([202612221029, q, s + 1, i]), stages
            )
            counts[outcome] += 1
            if marks:
                detail.append([i, outcome, *marks])
        print(q, s, counts, stages, flush=True)
        panels.append(dict(q=q, sign=s, counts=dict(counts), hits=detail))
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sample = run()
    if not RECORD.exists():
        with RECORD.open("x") as f:
            for panel in sample:
                print(json.dumps(panel, separators=(",", ":")), file=f)
    assert [json.loads(line) for line in RECORD.read_text().splitlines()] == sample
