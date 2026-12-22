"""All answers retained. Supplied preparation, then native free offers to settlement."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import event
from model.candidate_laws.duet.receipts import same
from . import draw, mirror, trail, trigger

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220256
COUNT = 256


def run(arm, n):
    rng = np.random.default_rng([SEED, ord(arm), n])
    sign = 1 - 2 * (n % 2)
    sim = trigger.opening(sign)
    waits = changes = 0

    def obtain(op, outcome):
        nonlocal waits, changes
        assert not set(sim.actors(op)).intersection(mirror.LISTEN)
        while True:
            rec, answers = sim.compare(op, rng)
            if rec["outcome"] == "waiting":
                waits += 1
                continue
            assert rec["outcome"] == outcome
            changes += sum(r["kind"] == "phase" and r["answer"] != 4 for r in answers)
            return

    for path in trigger.PAY[arm]:
        for a, b in zip(path, path[1:]):
            obtain(
                event(sim, tuple(sorted((a, b))), int(a > b), "reserve"), "transferred"
            )

    def move(a, b, s):
        obtain(event(sim, tuple(sorted((a, b))), int((a < b) == (s < 0))), "odd")

    path = trigger.WRITERS[arm]
    for a, b in zip(path, path[1:]):
        move(a, b, sign)
    rec, _ = sim.compare(mirror.MARK, rng)
    assert rec["outcome"] in ("waiting", "stable")
    move(10, 14, -sign)
    assert max(abs(trail.contrasts(sim))) <= 2
    obtain(event(sim, (13, 14), (n // 2) % 2), "strict")
    assert trail.ledger(sim) == [2, 7, 0]
    clocks = {i: [0, 0] for i in mirror.LISTEN}
    first = {}
    payments = []
    releases = []
    while max(abs(trail.contrasts(sim))) > 2:
        op = law.proposal(rng, sim)
        rec, replies = sim.compare(op, rng)
        for a in replies:
            i = a["home"]
            assert a["kind"] == "readiness"
            if i in clocks:
                clocks[i][0] += 1
                clocks[i][1] += int(a["answer"] == "ready")
                if rec["outcome"] == "released":
                    first.setdefault(i, clocks[i].copy())
        if rec["outcome"] == "released":
            releases.append(op.index)
            payments.append(sim.actors(op)[op.choice])
    assert tuple(releases) == trigger.FACES[arm]
    assert trail.ledger(sim) == [10, 3, 0]
    assert sim.electric[event(sim, mirror.LISTEN, 0).index] == -sign
    return [
        waits,
        changes,
        *first[6],
        *first[15],
        payments.count(6),
        payments.count(15),
    ]


def arm_summary(arm):
    records = np.array([run(arm, n) for n in range(COUNT)])
    w, c, q6, t6, q15, t15, p6, p15 = records.T
    return dict(
        total=COUNT,
        preparation_waits=int(w.sum()),
        with_other_tags=int((c > 0).sum()),
        question_gap=draw.moment(q6 - q15),
        tick_gap=draw.moment(t6 - t15),
        credits6=np.bincount(p6, minlength=3).tolist(),
        credits15=np.bincount(p15, minlength=3).tolist(),
        first_eight=records[:8].tolist(),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    return dict(seed=SEED, arms={k: arm_summary(k) for k in trigger.WRITERS})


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
    for k, arm in data["arms"].items():
        print(k, arm["tick_gap"], arm["with_other_tags"])
