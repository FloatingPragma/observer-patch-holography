"""Independently replay positive and negative signs. Predict before revealing the final answer."""

from collections import Counter
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from math import exp, log, pi
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import flight

HERE = Path(__file__).resolve().parent
FREE = HERE

NAMES = (
    "carried",
    "disabled",
    "reversed",
    "half",
    "twice",
    "home",
    "turns",
    "attempts",
    "dephased",
)


class Probe(law.ExponentialRepair):
    """Branch on receiver work. Never see either endpoint's archived terminal answers."""

    arm = None

    def measure(self, spec, probabilities, choices, rng, recorded):
        if self.arm is None:
            return super().measure(spec, probabilities, choices, rng, recorded)
        n = len(spec)
        choice = 0 if n < 2 else self.arm if n == 3 else int(np.argmax(probabilities))
        return super().measure(
            spec,
            probabilities,
            choices,
            None,
            [None] * n + [dict(answer=choices[choice])],
        )


def inspect(sim, row):
    # Only the setting, clocks, quoted prices and occurrence of a strict event.
    k, index, choice, mask, outcome, before, after = row[:7]
    op = law.Opportunity(flight.KINDS[k], index, choice)
    homes = sim.actors(op)
    assert list(sim.reserve2[list(homes)]) == before
    return op, homes, mask, flight.OUT[outcome]


def terminal(sim, op):
    probs = np.zeros(5)
    for j in range(3):
        trial = deepcopy(sim)
        trial.arm = j
        rec, rep = trial.compare(op)
        assert rec["outcome"] == "strict" and rep[3]["home"] == rep[5]["home"] == 1
        probs += rep[3]["probabilities"][j] * np.array(rep[5]["probabilities"])
    assert (
        abs(sum(probs) - 1) < 1e-12
        and abs(probs[0] - probs[3]) < 1e-12
        and probs[4] < 1e-24
    )
    return np.array([probs[0] + probs[3], probs[1], probs[2]])


def tape(run, graph):
    sign, rows, _ = run
    load = np.ones(20, int)
    load[0], load[1] = 1 + sign, 1 - sign
    sim = Probe(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.reserve2[:] = 6
    sim.reserve2[[0, 4, 6]] = 7
    sim.energy2 = sim.total()
    events = []
    for row in rows:
        op, homes, mask, outcome = inspect(sim, row)
        (holder,) = np.flatnonzero(sim.load == 1 + sign)
        if holder in homes:
            pos = homes.index(holder)
            ready = (mask >> pos) & 1
            setting = None
            if outcome in ("strict", "odd"):
                setting = (
                    int(sim.mesh.port[op.index]),
                    (1 if pos == 0 else -1) * (2 * op.choice - 1),
                )
            events.append((int(holder), ready, int(sim.reserve2[holder]), setting))
        if outcome == "strict":
            assert row is rows[-1] and homes == (0, 1) and holder == 0 and mask == 3
            return events, terminal(sim, op)
        choices = [
            "ready" if mask & (1 << i) else "wait" for i in range(len(homes))
        ] + row[7:]
        rec, replies = sim.compare(
            op, recorded_choices=[dict(answer=x) for x in choices]
        )
        assert rec["outcome"] == outcome and rec["after"]["reserve2"] == row[6]
        assert [r["answer"] for r in replies] == choices
    raise ValueError("No strict comparison")


def likelihood(events, omega=1 / 16, away=False):
    # Direct full probability density matrices, one update at every question.
    # Keep absolute mask probabilities until the very end.
    rho = np.zeros((len(NAMES), 3, 3), complex)
    rho[:, 0, 0] = 1
    common = 0.0
    for home, ready, q, turn in events:
        p = np.exp((np.array([0.0, 1.0, 1.0]) - q / 2) / 16)
        weight = np.sqrt(p if ready else 1 - p)
        common += log(max(weight) ** 2)
        phase = (
            -1j
            * (omega if home != 0 or not away else 1 / 16)
            * np.array(
                [
                    ready,
                    0,
                    -ready,
                    ready / 2,
                    2 * ready,
                    ready * (home == 0),
                    int(turn is not None),
                    1,
                    ready,
                ]
            )
        )
        factor = np.outer(np.exp(phase), weight)
        factor[:, 0] = weight[0]
        rho *= factor[:, :, None] * factor[:, None, :].conj()
        if ready:
            rho[-1, 0, 1:] = 0
            rho[-1, 1:, 0] = 0
        if turn:
            port, sense = turn
            u = law.pulse(port, sense * pi / 6)[:3, :3]
            rho = u @ rho @ u.conj().T
    joints = np.diagonal(rho.real, axis1=1, axis2=2)
    mass = joints.sum(axis=1)
    return joints / mass[:, None], np.log(mass) - common


def collect():
    raw = gzip.decompress((FREE / "release.json.gz").read_bytes())
    books = json.loads(raw)
    assert len(books) == 6144
    graph = law.graph()
    chosen = {}
    # Use prefix motion and length only, never a measured terminal result.
    for i, run in enumerate(books):
        sign, rows, _ = run
        if len(rows) > 600:
            continue
        moving = any(len(r) == 9 and 0 in graph[0].pair[r[1]] for r in rows[:-1])
        cat = "long" if len(rows) > 300 else "medium" if len(rows) > 80 else "short"
        key = (sign, moving, cat)
        chosen.setdefault(key, i)
        if len(chosen) == 12:
            break
    assert len(chosen) == 12
    # Additional pre-answer test cases with several paid legs.
    extra = {1: 0, -1: 0}
    for i, (sign, rows, _) in enumerate(books):
        if i in chosen.values() or len(rows) > 300 or extra[sign] >= 6:
            continue
        if sum(len(r) == 9 and 0 in graph[0].pair[r[1]] for r in rows[:-1]) >= 4:
            chosen[sign, "multi", extra[sign]] = i
            extra[sign] += 1
        if len(chosen) == 24:
            break
    assert len(chosen) == 24
    from . import carrier, meter

    assert meter.MODELS == NAMES
    audit = []
    err = []
    counterfactual = [0] * 3
    for i in sorted(chosen.values()):
        run = books[i]
        events, native = tape(run, graph)
        pred, logmask = likelihood(events)
        err.extend(abs(native - pred[0]))
        # Now reveal the final tag and compare with the reader under review.
        own, tag, sign, moves = carrier.track(run, Counter(), Counter(), Counter())
        assert events == own and tag == run[1][-1][-1] % 3
        joint, mass, coeff = meter.read(own, tag)
        away = meter.read(own, tag, "away")[2]
        logs = np.log(pred[:, tag])
        err.extend(abs(np.log(joint / mass) - logs))
        err.extend(abs(np.log(mass) - logmask))
        for candidate in range(3):
            if min(pred[:, candidate]) > 1e-10:
                zj, zm, _ = meter.read(own, candidate)
                err.extend(abs(np.log(zj / zm) - np.log(pred[:, candidate])))
                counterfactual[candidate] += 1
        for w in (-2.9, -0.0625, 0.2, 2.0):
            test, mm = likelihood(events, w)
            target = abs(coeff @ np.exp(-1j * w * np.arange(len(coeff)))) ** 2
            err.append(abs(target - test[0, tag] * exp(mm[0])))
            test, mm = likelihood(events, w, True)
            target = abs(away @ np.exp(-1j * w * np.arange(len(away)))) ** 2
            err.append(abs(target - test[0, tag] * exp(mm[0])))
        audit.append(
            dict(
                trial=i,
                sign=sign,
                offers=len(run[1]),
                moves=moves,
                holder_questions=len(own),
                forecast=np.round(native, 10).tolist(),
                tag=int(tag),
                conditional_log_gain=np.round(logs[0] - logs[1:], 9).tolist(),
            )
        )
    assert max(err) < 1e-8
    return dict(
        pin=sha256(raw).hexdigest(),
        models=list(NAMES[1:]),
        cases=audit,
        positive_conditional_checks=counterfactual,
        maxtol="1e-8",
        comparisons=len(err),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = collect()
    receipt = HERE / "replay.json"
    if receipt.is_file():
        assert result == json.loads(receipt.read_text())
    print(json.dumps(result, indent=2))
