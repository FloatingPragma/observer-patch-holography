"""Two stable prefixes, one cancellation contact, opposite arrival orders."""

from copy import deepcopy
import json
from math import exp, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import mirror, rates, trail

OUT = Path(__file__).with_suffix(".json")
WRITERS = {"L": (0, 1, 2, 9, 18, 13), "R": (0, 4, 7, 17, 12, 13)}
PAY = {
    "L": ((8, 18, 9), (3, 2), (0, 1), (13, 18)),
    "R": ((3, 4, 7), (8, 17), (0, 4), (13, 12)),
}
FACES = {"L": (8, 1, 9, 5), "R": (3, 2, 11, 4)}


def opening(sign):
    sim = trail.opening(sign)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 3, 8, 10, 13, 14]] += [6, 1, 1, 1, 2, 1]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def prepare(sign, arm, choice=0):
    sim = opening(sign)
    chance = 1.0
    for path in PAY[arm]:
        for a, b in zip(path, path[1:]):
            assert not set((a, b)).intersection(sim.actors(mirror.MARK))
            j = event(sim, tuple(sorted((a, b))), 0).index
            op = law.Opportunity("reserve", j, int(a > b))
            rec, replies = sim.compare(op, Branch((0, 0)))
            assert rec["outcome"] == "transferred"
            chance *= (2 / 1200) * prod(r["probabilities"][0] for r in replies)
    before = float(chance)
    path = WRITERS[arm]
    assert not set(path).intersection(sim.actors(mirror.MARK))
    steps = []
    for i, (a, b) in enumerate([*zip(path, path[1:]), (10, 14), (13, 14)]):
        assert np.max(abs(trail.contrasts(sim))) <= 2
        assert trail.ledger(sim) == [12 - 2 * i, i, 2]
        if i == 5:
            # First comparison of both listeners and of the sign waiting at 10.
            marker = sim.snapshot(mirror.MARK)
            assert deepcopy(sim).apply(mirror.MARK)["outcome"] == "stable"
            # Integrate all payees and all answers, leaving the same rays.
            chance /= 48
        s = -sign if i == 5 else sign
        bit = choice if i == 6 else int((a < b) == (s < 0))
        op = event(sim, tuple(sorted((a, b))), bit)
        key = (0, 0, 2, 4) if i < 6 else (0, 0, 2, 2, 4, 4)
        rec, answers = sim.compare(op, Branch(key))
        assert rec["outcome"] == ("strict" if i == 6 else "odd")
        chance *= (
            13
            / 1200
            * prod(r["probabilities"][k] for r, k in zip(answers, key, strict=True))
        )
        steps.append(rec)
    assert chance > 0
    assert trail.ledger(sim) == [2, 7, 0]
    assert np.flatnonzero(sim.reserve2 - 6).tolist() == [13, 14]
    trail.check(abs(sim.hands[:, 4]), 1)
    return sim, dict(
        transfers=[list(p) for p in PAY[arm]],
        path=list(path),
        transfer_word_probability=before,
        log10_specified_word=float(np.log10(chance)),
        marker=marker,
        last_two=steps[-2:],
        launch=sim.electric.tolist(),
    )


def follow(sim, arm, sign):
    t = deepcopy(sim)
    edge = event(t, mirror.LISTEN, 0).index
    stamps = {i: [] for i in mirror.LISTEN}
    previous = {13, 14}
    common, words = [], []
    for k, f in enumerate(FACES[arm]):
        c = trail.contrasts(t)
        assert np.flatnonzero(abs(c) > 2).tolist() == [f]
        assert abs(c[f]) == 3 and t.electric[edge] == 0
        assert trail.ledger(t) == [2 + 2 * k, 7 - k, 0]
        active = set(t.face_homes[f])
        common.append(sorted(active & previous))
        assert len(common[-1]) == 2
        previous = active
        op = law.Opportunity("face", f, 0)
        receipt, _ = t.compare(op, Branch((0,) * 5))
        assert receipt["outcome"] == "released"
        words.append(receipt)
        for i in active.intersection(stamps):
            stamps[i].append(int(t.electric[edge]) if edge in t.face_edges[f] else 0)
    assert max(abs(trail.contrasts(t))) <= 2 and trail.ledger(t) == [10, 3, 0]
    assert stamps[6] == ([-sign] if arm == "L" else [0, -sign])
    assert stamps[15] == ([0, -sign] if arm == "L" else [-sign])
    return t.electric, dict(
        local={str(i): x for i, x in stamps.items()}, common=common, releases=words
    )


def compare(sign, choice):
    arms = {}
    for arm in WRITERS:
        sim, notes = prepare(sign, arm, choice)
        end, tape = follow(sim, arm, sign)
        arms[arm] = {**notes, **tape}
        if arm == "L":
            reference = sim
            target = end
        else:
            np.testing.assert_array_equal(target, end)
            np.testing.assert_array_equal(reference.reserve2, sim.reserve2)
            diff = reference.electric - sim.electric
            assert not (sim.divergence @ diff).any()
            assert not diff[np.isin(sim.mesh.pair, mirror.LISTEN).any(axis=1)].any()
            assert not diff[event(sim, (13, 14), 0).index]
            assert (diff @ diff) == 10
    for label in ("marker", "last_two", "transfer_word_probability"):
        assert arms["L"][label] == arms["R"][label]
    return dict(sign=sign, choice=choice, arms=arms, final=end.tolist())


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    receipts = [compare(s, c) for s in (1, -1) for c in range(2)]
    q = rates.HOME / (rates.FACE * rates.D**5)
    drift = sum(exp(j / 16) - 1 for j in range(1, 4))
    counts = {}
    for arm, faces in FACES.items():
        touched = set(WRITERS[arm]) | {10, 14}
        sim = opening(1)
        counts[arm] = [len(set(sim.face_homes[f]) & touched) for f in faces]
    assert counts == {"L": [4, 3, 2, 2], "R": [4, 3, 3, 1]}, counts
    worst = [max(x[i] for x in counts.values()) for i in range(4)]
    wide = sum(
        (exp(j / 16) - 1) * exp(u * law.GAMMA / 16) for j, u in enumerate(worst[:3], 1)
    )
    assert drift < wide < 1
    return dict(
        receipts=receipts,
        moved_on_face=counts,
        any_tags=dict(
            questions=[q, q * exp((4 + worst[3] * law.GAMMA) / 16)],
            ticks=[
                rates.D * q * (1 - wide),
                rates.D * q * (exp((4 + worst[3] * law.GAMMA) / 16) + wide),
            ],
        ),
        questions=[q, q * exp(4 / 16)],
        ticks=[rates.D * q * (1 - drift), rates.D * q * (exp(4 / 16) + drift)],
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["questions"], result["ticks"])
