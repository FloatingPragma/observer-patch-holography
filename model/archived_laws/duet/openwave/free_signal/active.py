"""A charged comparison after two cancellations with identical passive readings."""

from collections import Counter
from copy import deepcopy
import json
from math import exp, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import passive
from ..face_signal.rates import settings

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220328
TRIALS = 8


def move(sim, a, b, t):
    return event(sim, tuple(sorted((a, b))), int((a < b) == (t < 0)))


def prepare(opening, word, x, y, a, b, t):
    chance = []
    sim = passive.prepare(
        opening,
        word + [("reserve", y, x), ("reserve", x, a)],
        (b, 7),
        probe_sign=t,
        audit=chance,
    )
    assert sim.load[b] == 1 + t and sim.load[a] == 1 and sim.load[x] == 1
    op = move(sim, b, a, t)
    branch = Branch((0, 0, 2, 4))
    result, replies = sim.compare(op, branch)
    assert result["outcome"] == "odd" and result["before"]["electric"] == [0]
    assert sim.reserve2[a] == 6 and sim.reserve2.sum() <= 123
    assert sim.load[a] == 1 + t and np.count_nonzero(sim.load - 1) == 1
    for f in np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2):
        assert a in sim.face_homes[f] and b in sim.face_homes[f]
    np.testing.assert_allclose(np.abs(sim.hands[:, :3]), 0, rtol=0, atol=1e-12)
    p = (
        chance[0]
        * 13
        / 1200
        * prod(
            r["probabilities"][k] for r, k in zip(replies, branch.indices, strict=True)
        )
    )
    assert p > 0
    return sim, p


def test_gate(sim, a, x, t):
    op = move(sim, a, x, t)
    z = deepcopy(sim)
    rec, _ = z.compare(op, Branch((0, 0)))
    got = int(z.load[x] - 1)
    assert got in (0, t) and z.load[a] == 1 + t - got
    assert (rec["outcome"] == "odd") == bool(got)
    assert (rec["outcome"] == "insufficient_reserve") == (not got)
    return [got, int(z.reserve2[x]), int(z.reserve2[a])]


def lottery(rng, sim, a, x, t, book, counts, allowed):
    """No conditioning on approvals or settings at the first new question."""
    for _ in range(TRIALS):
        trial = deepcopy(sim)
        while True:
            op = book[rng.integers(len(book))]
            rec, replies = trial.compare(op, rng)
            if a in trial.actors(op):
                break
        if op == move(trial, a, x, t):
            if rec["outcome"] == "waiting":
                counts["wait"] += 1
            elif trial.load[x] == 1 + t:
                assert allowed
                counts["moved"] += 1
            else:
                assert not allowed and rec["outcome"] == "insufficient_reserve"
                counts["blocked"] += 1
        else:
            counts["other"] += 1


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    _, D, _ = passive.graph()
    neighbours = [set(np.flatnonzero(row < 0).tolist()) for row in D @ D.T]
    rng = np.random.Generator(np.random.Philox(SEED))
    book = settings()
    counts = {str(i): Counter() for i in (0, 1)}
    examples = {}
    panels = 0
    smallest = 1.0
    for o1, o2, w1, w2 in passive.pairs(pad=True):
        for side, outer in enumerate((o1[1], o2[0])):
            a = outer[0]
            (x,) = neighbours[a].intersection(o1[0])
            (y,) = set(o1[0]) - {x}
            b = min(neighbours[a] - set(o1[0] + o1[1] + o2[0]))
            for t in (-1, 1):
                pair = []
                gates = []
                for arm, (o, w) in enumerate(((o1, w1), (o2, w2))):
                    sim, p = prepare(o, w, x, y, a, b, t)
                    smallest = min(smallest, p)
                    pair.append(sim)
                    got = test_gate(sim, a, x, t)
                    allowed = side == arm and t == 2 * side - 1
                    assert got[0] == (t if allowed else 0)
                    gates.append(got)
                    panels += 1
                left, right = pair
                assert np.array_equal(left.reserve2, right.reserve2)
                assert np.array_equal(left.load, right.load)
                assert np.array_equal(
                    left.cycles.T @ (left.electric - right.electric), np.zeros(12)
                )
                assert sum(a in left.actors(op) for op in book) == 165
                if t == 2 * side - 1:
                    for arm, sim in enumerate(pair):
                        lottery(
                            rng,
                            sim,
                            a,
                            x,
                            t,
                            book,
                            counts[str(int(side == arm))],
                            side == arm,
                        )
                if (o1[0], o1[1]) == ((1, 2), (0, 5)):
                    examples[f"{side} {t}"] = dict(
                        path=[b, a, x],
                        gates=gates,
                        prices=left.reserve2.tolist(),
                        sums=(left.cycles.T @ left.electric).tolist(),
                    )
    assert panels == 1440 and len(examples) == 4
    for group in counts.values():
        assert sum(group.values()) == 360 * TRIALS
    return dict(
        seed=SEED,
        panels=panels,
        min_chance=smallest,
        examples=examples,
        trials_per_arm=360 * TRIALS,
        counts=counts,
        probability=[
            13 / 165 * exp(-law.BETA * (q + 3 - 2 * law.GAMMA)) for q in (4.5, 3)
        ],
    )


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
    print(result["counts"], result["probability"])
