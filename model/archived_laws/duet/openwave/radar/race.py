"""Second transfers before two nested sets of local interruptions on Duet L0."""

from collections import Counter
from copy import deepcopy
from itertools import product
import json
from math import cosh, exp, prod
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from ..face_signal.rates import settings
from .release import start

OUT = Path(__file__).with_suffix(".json")
SLOTS = Counter(settings())
TARGETS = (0, 2, 5)


def close(left, right):
    np.testing.assert_allclose(left, right, rtol=0, atol=2e-12)


def rate(h):
    return exp(-law.BETA * (h / 2 - law.GAMMA))


def branches(sim, op):
    """Sum downstream detector tags by retaining the two readiness probabilities."""
    for key in product(range(2), repeat=2):
        trial = deepcopy(sim)
        row, answers = trial.compare(op, Branch(key))
        ready = answers[:2]
        assert all(r["kind"] == "readiness" for r in ready)
        mass = prod(r["probabilities"][b] for r, b in zip(ready, key, strict=True))
        yield trial, row, {r["home"]: r["answer"] for r in ready}, mass


def common_start(sim, j):
    if j == 0:
        return sim
    # Representative immediate common question. Other disjoint histories may
    # also qualify. The race begins at the shared wait with label 7 confirmed.
    states = []
    for bit in range(2):
        op = event(sim, (1, j), bit)
        total = 0.0
        for trial, row, answers, mass in branches(sim, op):
            if answers[1] == "wait":
                assert row["outcome"] == "waiting" and row["before"]["reserve2"][1] == 7
                assert row["before"] == row["after"]
                close(abs(trial.hands[[1, j], :]), abs(sim.hands[[1, j], :]))
                total += mass
                states.append(trial)
        close(total, 1 - rate(sim.reserve2[1]))
    assert len(states) == 4
    return states[0]


def odds(p):
    return p / (1 - p)


def arm(opening, j):
    sim = common_start(opening, j)
    watched = {1, j}
    interruptions = Counter()
    success = 0.0
    other = 0.0
    ready_other = 0.0
    clocks = Counter()
    for op, k in SLOTS.items():
        homes = set(sim.actors(op))
        if not homes & watched:
            continue
        if op.kind != "load":
            interruptions[op.kind] += k
            continue
        total = 0.0
        for trial, row, answers, mass in branches(sim, op):
            total += mass
            if homes == watched:
                for i in watched:
                    clocks[i] += k * mass * (answers[i] == "ready")
                if row["before"]["load"] != row["after"]["load"]:
                    assert trial.load[1] == 1 and trial.load[j] == sim.load[1]
                    success += k * mass
                    continue
            elif 1 in homes:
                other += k * mass
                if answers[1] == "ready":
                    ready_other += k * mass
                    continue
            # Every surviving local load event preserves the sufficient data.
            assert row["before"] == row["after"]
            assert np.max(abs(trial.hands[[1, j], :3])) < 1e-12
        close(total, 1)
    assert interruptions == {"reserve": 20, "face": 100}
    p, q = clocks[1] / 26, clocks[j] / 26
    close([p, q], [rate(sim.reserve2[1]), rate(sim.reserve2[j])])
    funded = j == 0 or int(sim.reserve2[1]) >= 7
    close([other, ready_other, success], [52, 52 * p, 13 * funded * p * q])
    common = sum(interruptions.values())
    R = success / (success + common + other)
    R_ready = success / (success + common + ready_other)
    holder = recipient = None
    if funded:
        holder = (172 * odds(R) / odds(R_ready) - 120) / 52
        recipient = 172 * odds(R) / (13 * holder)
        close([holder, recipient], [p, q])
    return dict(funded=funded, R=R, R_ready=R_ready, p1=holder, pj=recipient)


def case(r, e, t):
    sim = start(r, e, t)
    h = r - 1 + 2 * t * e
    assert sim.load[1] == 1 + t and np.all(np.delete(sim.load, 1) == 1)
    assert sim.reserve2[[0, 1, 2, 5]].tolist() == [h, h, 7, 7]
    assert np.max(abs(sim.hands[:, :3])) < 1e-12
    assert sim.electric[event(sim, (0, 1), 0).index] == e - t
    arms = {str(j): arm(sim, j) for j in TARGETS}
    assert same(arms["2"], arms["5"])
    return dict(r=r, e=e, t=t, h=h, arms=arms)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = {
        (r, e, t): case(r, e, t) for r, e, t in product((9, 10), (-1, 0, 1), (-1, 1))
    }
    matched = blocked = 0
    ratios = {}
    for (r, e, t), row in cases.items():
        blocked += sum(not arm["funded"] for arm in row["arms"].values())
        if not e:
            continue
        control = case(r + 2 * t * e, 0, t)
        assert same(row["arms"], control["arms"])
        matched += 1
        for j, a in row["arms"].items():
            if a["funded"]:
                blank = cases[r, 0, t]["arms"][j]
                ratio = odds(a["R"]) / odds(blank["R"])
                close(ratio, exp(-t * e * (2 if j == "0" else 1) / 16))
                ratios[r, e, t, j] = ratio
    assert matched == 8 and blocked == 4
    even = {}
    for j in ("0", "2", "5"):
        a, b = [ratios[10, 1, t, j] for t in (-1, 1)]
        close([a * b, (a + b) / 2], [1, cosh((2 if j == "0" else 1) / 16)])
        even[j] = (a + b) / 2
    return dict(
        cases=list(cases.values()),
        matched_controls=matched,
        blocked_arms=blocked,
        slots=dict(reserve=20, face=100, other_load=52, moving_setting=13),
        even_odds=even,
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Duet second transfer comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
