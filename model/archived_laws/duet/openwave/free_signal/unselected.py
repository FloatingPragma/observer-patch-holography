"""Unselected preparation outcomes on the two opposing gates at 0 and 3."""

from collections import Counter
import json
from math import exp
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import event
from model.candidate_laws.duet.receipts import same
from . import active, passive

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220330
N = 256


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    o1, o2, w1, w2 = next(
        v for v in passive.pairs(pad=True) if v[0] == ((1, 2), (0, 5))
    )
    rng = np.random.Generator(np.random.Philox(SEED))
    data = []
    for t, a, x, y in ((-1, 0, 1, 2), (1, 3, 2, 1)):
        for i, (o, w) in enumerate(((o1, w1), (o2, w2))):
            count = Counter()
            tags = Counter()
            for _ in range(N):
                sim = passive.prepare(o, [], (4, 7), probe_sign=t)
                sequence = w + [("reserve", y, x), ("reserve", x, a), ("odd", 4, a)]
                for name, u, v in sequence:
                    endpoints = tuple(sorted((u, v)))
                    if name == "reserve":
                        op = event(sim, endpoints, int(u > v), "reserve")
                    elif name == "strict":
                        op = event(sim, endpoints, 0)
                    else:
                        op = active.move(sim, u, v, int(sim.load[u] - 1))
                    while True:
                        r, replies = sim.compare(op, rng)
                        if r["outcome"] != "waiting":
                            break
                        count["refusals"] += 1
                    if name == "reserve":
                        assert r["outcome"] in ("empty_reserve", "transferred")
                    else:
                        assert r["outcome"] == name
                    for item in replies:
                        if item["kind"] == "phase":
                            tags[str(item["answer"])] += 1
                assert sim.load[a] == 1 + t and sim.reserve2[a] == 6
                while True:
                    op = law.proposal(rng, sim)
                    rec, _ = sim.compare(op, rng)
                    if a in sim.actors(op):
                        break
                if op != active.move(sim, a, x, t):
                    count["other"] += 1
                elif rec["outcome"] == "waiting":
                    count["wait"] += 1
                elif sim.load[x] == 1 + t:
                    assert 2 * i - 1 == t
                    count["arrived"] += 1
                else:
                    assert 2 * i - 1 != t and rec["outcome"] == "insufficient_reserve"
                    count["blocked"] += 1
            assert sum(count.values()) - count["refusals"] == N
            data.append(
                dict(
                    t=t,
                    home=a,
                    arm=i,
                    counts=dict(count),
                    preparation_tags=dict(sorted(tags.items())),
                )
            )
    return dict(
        seed=SEED,
        openings_per_cell=N,
        minimum_any_hand=13 / 165 * exp(-law.BETA * 7.5),
        panels=data,
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print([p["counts"] for p in data["panels"]])
