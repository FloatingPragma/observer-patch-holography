"""Release at identical arrival prices. Predict the next hit on the adjacent edge."""

import json
from math import prod, exp
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.release import touch
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def step(sim, op, key):
    result, answers = sim.compare(op, Branch(key))
    weight = prod(a["probabilities"][i] for a, i in zip(answers, key))
    assert 0 < weight <= 1
    return result, weight, answers


def prepare(s, t, extra, graph):
    loads = np.ones(20, int)
    loads[0], loads[1], loads[6] = 1 + s, 1 - s, 1 + t
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    n = 9 + 2 * s * t
    sim.reserve2[[0, 5, 6, 13]] = [n - 1, 6 + extra, n + 1, 6 + 4 * (1 - s * t)]
    sim.energy2 = sim.total()
    assert sim.energy2 == 136 + extra
    mass = 1.0
    for a, b, choice, key in (
        (0, 1, 0, (0, 0, 2, 2, 4, 4)),
        (0, 6, int(t > 0), (0, 0, 2, 4)),
        (0, 1, int(t < 0), (0, 0, 2, 4)),
    ):
        result, w, _ = step(sim, event(sim, (a, b), choice), key)
        mass *= w
        assert result["outcome"] in ("odd", "strict")
    assert sim.load[1] == 1 + t and (sim.load != 1).sum() == 1
    face = law.Opportunity("face", 5, 4)
    sites = sim.actors(face)
    assert sites == (0, 1, 5, 6, 15) and sim.reserve2[list(sites)].tolist() == [
        8,
        8,
        6 + extra,
        6,
        6,
    ]
    assert np.linalg.norm(sim.hands[:, :3]) < 1e-11
    e = event(sim, (1, 5), int(t < 0))
    before = sim.electric[e.index]
    assert before == 0
    d = abs(int(sim.cycles[:, 5] @ sim.electric))
    assert d == 2 + s * t
    return sim, face, e, d, mass, sites


def run(s, t, extra, wait, graph):
    sim, face, e, d, mass, sites = prepare(s, t, extra, graph)
    rec, face_weight, answers = step(sim, face, (0, 0, 0, 0, int(wait)))
    released = not wait and s == t
    assert rec["outcome"] == (
        "waiting" if wait else "released" if released else "stable"
    )
    assert sim.reserve2[15] == 6 + 2 * int(released)
    assert sim.electric[e.index] == t * int(released)
    p = float(answers[1]["probabilities"][0])
    r = float(answers[2]["probabilities"][0])
    c = 1 - 2 * int(released)
    allowed = extra or released
    record, price, check = step(sim, e, (0, 0))
    assert abs(price - p * r) < 1e-12
    assert record["outcome"] == ("odd" if allowed else "insufficient_reserve")
    trigger = (1 / 240) / float(touch(sim, set(sites)))
    move = (13 / 1200) / float(touch(sim, {1, 5}))
    first_hit = trigger * face_weight * move * p * r * int(bool(allowed))
    next_ready = None
    if allowed:
        assert sim.load[5] == 1 + t and sim.reserve2[5] == 8 - c
        _, _, follow = step(sim, event(sim, (1, 5), 0, "reserve"), (1, 0))
        next_ready = follow[1]["probabilities"][0]
        assert abs(next_ready - exp((law.GAMMA - 4 + c / 2) / 16)) < 1e-11
    return dict(
        preparation=mass,
        ready_at_1=p,
        ready_at_5=r,
        contrast=d,
        face=rec["outcome"],
        offer=record["outcome"],
        cost=c if allowed else None,
        face_response=face_weight,
        trigger=trigger,
        move_setting=move,
        free_hit=first_hit,
        after_at_5=next_ready,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    rows = {}
    for t in (1, -1):
        for x in (0, 1):
            for w in (False, True):
                a, b = [run(s, t, x, w, graph) for s in (t, -t)]
                for k in ("ready_at_1", "ready_at_5", "face_response"):
                    assert abs(a[k] - b[k]) < 1e-12
                if x:
                    assert (
                        0 < b["free_hit"] and abs(a["free_hit"] - b["free_hit"]) < 1e-12
                    )
                else:
                    assert b["free_hit"] == 0 and (a["free_hit"] > 0) == (not w)
                rows[f"{t}/{x}/{int(w)}"] = dict(like=a, opposite=b)
    return rows


if __name__ == "__main__":
    report = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(report, indent=1) + "\n")
    assert same(report, json.loads(RECEIPT.read_text()))
    print(report["1/0/0"], report["1/1/0"])
