"""The full Duet lottery on upper hands after the last strict contact."""

from copy import deepcopy
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch
from model.candidate_laws.duet.receipts import same
from . import rates, trail, trigger

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220248
N = 65536
CHECK = 4
BATCH = 8192


def readout(sim, word_expected):
    """Unsigned contrast before a face-5 question on each possible release prefix."""
    t = deepcopy(sim)
    word, incoming = [], []
    while True:
        circulation = t.electric @ t.cycles
        enabled = np.flatnonzero(abs(circulation) > 2)
        if not len(enabled):
            break
        assert len(enabled) == 1
        j = int(enabled[0])
        incoming.append(abs(int(circulation[5])))
        word.append(j)
        t.apply(law.Opportunity("face", j, 0))
    assert word == list(word_expected)
    return np.array(word), np.array(incoming)


def replay(sim, table, trace, word):
    """Reconstruct each clock separately from native replies and compare the detector."""
    t = deepcopy(sim)
    tape = {0: [], 6: [], 15: []}
    arrivals = {}
    first = quiet = paid = None
    stage = lost = 0
    payee = None
    for idx, mask in trace:
        op = table[idx]
        homes = t.actors(op)
        first_here = first is None and op.kind == "face" and op.index == 5
        if first_here:
            first = abs(int(t.electric @ t.cycles[:, 5]))
            quiet = -1 if lost else stage
        rec, answers = t.compare(
            op, Branch(tuple(int((mask >> i) & 1) for i in range(len(homes))))
        )
        for h, answer in zip(homes, answers, strict=True):
            assert answer["home"] == h
            if h in tape:
                tape[h].append(answer["answer"] == "ready")
        if first_here:
            paid = int(rec["outcome"] == "released")
        if rec["outcome"] == "transferred":
            lost = 1
        if rec["outcome"] == "released":
            assert op.index == word[stage]
            for i in (6, 15):
                if i in homes and i not in arrivals:
                    arrivals[i] = [len(tape[i]), sum(tape[i])]
            stage += 1
            payee = homes[op.choice]
    assert stage == len(word) and max(abs(t.electric @ t.cycles)) <= 2
    assert np.sum(t.reserve2 - 6) == 2 + 2 * stage
    t.check()
    t.budget_check()
    return [
        (first or 0) if stage == 5 else 0,
        paid if stage == 5 else 0,
        quiet if stage == 5 else -1,
        1 - lost,
        int(payee == 6),
        len(tape[0]),
        len(tape[6]),
        sum(tape[0]),
        sum(tape[6]),
        len(tape[15]),
        sum(tape[15]),
        *arrivals[6],
        *arrivals[15],
    ]


def sample(sign, arm="A"):
    if arm == "A":
        sim = trail.prepare(sign)
        expected = trail.FACES
    else:
        sim, _ = trigger.prepare(sign, arm)
        expected = trigger.FACES[arm]
    word, incoming = readout(sim, expected)
    table = rates.settings()
    all_homes = [sim.actors(op) for op in table]
    actors = np.array([list(h) + [20] * (5 - len(h)) for h in all_homes])
    home = np.array(
        [[list(h).index(i) if i in h else 5 for i in (0, 6, 15)] for h in all_homes]
    )
    # 20 is a padding column of readiness one. 5 is an absent observer.
    face = np.array([op.index if op.kind == "face" else -1 for op in table])
    target = np.array(
        [
            h[op.choice] if op.kind == "face" else -1
            for op, h in zip(table, all_homes, strict=True)
        ]
    )
    donor = np.array(
        [
            h[op.choice] if op.kind == "reserve" else 20
            for op, h in zip(table, all_homes, strict=True)
        ]
    )
    receiver = np.array(
        [
            h[1 - op.choice] if op.kind == "reserve" else 20
            for op, h in zip(table, all_homes, strict=True)
        ]
    )
    ready = np.array([rates.D * rates.R**i for i in range(13)] + [1.0])
    rng = np.random.Generator(np.random.Philox([SEED, int(sign < 0), "ALR".index(arm)]))
    if arm == "A":
        marker = law.Opportunity("face", 4, 0)
        assert set(sim.actors(marker)) == {6, 10, 11, 15, 16}
        assert deepcopy(sim).apply(marker)["outcome"] == "stable"
    # Each first receipt comes on the penultimate or final release.
    first_index = [
        next(k + 1 for k, f in enumerate(word) if i in sim.face_homes[f])
        for i in (6, 15)
    ]
    traces = [[] for _ in range(CHECK)]
    scores = np.zeros((N, 15), np.int32)
    scores[:, 2] = -1
    scores[:, 3] = 1
    for base in range(0, N, BATCH):
        z = scores[base : base + BATCH]
        h = np.zeros((BATCH, 21), np.int16)
        h[:, :20] = sim.reserve2 - 6
        h[:, 20] = 13
        k = np.zeros(BATCH, int)
        live = np.arange(BATCH)
        while len(live):
            ix = rng.integers(len(table), size=len(live))
            f = face[ix]
            persons = actors[ix]
            ok = rng.random(persons.shape) < ready[h[live[:, None], persons]]
            joint = ok.all(axis=1)
            if base == 0:
                for i in range(min(CHECK, len(live))):
                    if live[i] < CHECK:
                        mask = int((~ok[i]) @ (1 << np.arange(5)))
                        traces[live[i]].append([int(ix[i]), mask])
            for j, (q, t) in enumerate(((5, 7), (6, 8), (9, 10))):
                slot = home[ix, j]
                hit = np.flatnonzero(slot < 5)
                who = live[hit]
                z[who, q] += 1
                z[who, t] += ok[hit, slot[hit]]
            pay = joint & (f == word[k[live]])
            if arm == "A":
                test = (f == 5) & (z[live, 0] == 0)
                first = live[test]
                z[first, 0] = incoming[k[first]]
                z[first, 1] = pay[test]
                z[first, 2] = np.where(z[first, 3], k[first], -1)
            src = donor[ix]
            transfer = joint & (src != 20) & (h[live, src] > 0)
            paying = live[transfer]
            h[paying, src[transfer]] -= 1
            h[paying, receiver[ix[transfer]]] += 1
            z[paying, 3] = 0
            advancing = live[pay]
            payees = target[ix[pay]]
            h[advancing, payees] += 2
            k[advancing] += 1
            for a, (q, t) in enumerate(((6, 8), (9, 10))):
                arr = advancing[k[advancing] == first_index[a]]
                z[arr, 11 + 2 * a] = z[arr, q]
                z[arr, 12 + 2 * a] = z[arr, t]
            z[advancing, 4] = payees == 6
            live = live[k[live] < len(word)]
        assert (h[:, :20].sum(axis=1) == 2 + 2 * len(word)).all() and h.min() >= 0
    for i, trace in enumerate(traces):
        np.testing.assert_array_equal(scores[i], replay(sim, table, trace, word))
    assert (arm != "A" or (scores[:, 0] >= 1).all()) and (
        scores[:, 5:7] >= scores[:, 7:9]
    ).all()
    return scores, [len(t) for t in traces]


def moment(x):
    return dict(mean=float(np.mean(x)), se=float(x.std(ddof=1) / sqrt(len(x))))


def arrival(arm):
    # The clock laws are sign-independent in the upper sector.
    z, replayed = sample(1, arm)
    q6, t6, q15, t15 = z.T[11:]
    return dict(
        replayed=replayed,
        total=len(z),
        first_q6=moment(q6),
        first_q15=moment(q15),
        first_t6=moment(t6),
        first_t15=moment(t15),
        question_gap=moment(q6 - q15),
        tick_gap=moment(t6 - t15),
        single_tick_order=[
            int((t6 < t15).sum()),
            int((t6 == t15).sum()),
            int((t6 > t15).sum()),
        ],
    )


def summarize(z):
    magnitude, paid, stage, clean, last, q0, q6, t0, t6 = z.T[:9]

    def n(x):
        return int(np.count_nonzero(x))

    def ci(k):
        band = binomtest(k, len(z)).proportion_ci(0.995)
        return [float(band.low), float(band.high)]

    delta = q6 - q0
    return dict(
        total=len(z),
        magnitudes=np.bincount(magnitude, minlength=4)[1:].tolist(),
        at_least_two=ci(n(magnitude >= 2)),
        three=ci(n(magnitude == 3)),
        first_pays=n(paid),
        clean=n(clean),
        clean_and_home6=n(clean & last),
        clean_first=n(clean & paid),
        before_transfer=np.bincount(stage[stage >= 0], minlength=5).tolist(),
        paid_to_6=n(last),
        q0=moment(q0),
        q6=moment(q6),
        t0=moment(t0),
        t6=moment(t6),
        question_gap=moment(delta),
        squared_gap_residual=moment(
            delta**2 - (1 - rates.SHARED / rates.HOME) * (q0 + q6)
        ),
        shared_fraction=float(1 - np.mean(delta**2) / np.mean(q0 + q6)),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    batches = [sample(sign) for sign in (1, -1)]
    return dict(
        seed=SEED,
        panels=[
            dict(sign=s, replayed=counts, **summarize(z))
            for s, (z, counts) in zip((1, -1), batches, strict=True)
        ],
        pooled=summarize(np.vstack([z for z, _ in batches])),
        arrival={arm: arrival(arm) for arm in trigger.WRITERS},
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data["pooled"])
