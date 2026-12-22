"""Two later witnesses of a strict repair. Separate a shared mark from their own ticks."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import strict
from .pair_energy import neutral
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
LISTENERS = (2, 5)
TAGS = (0, 3, 4)
PAIR = (0, 3)


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)


def questions(law, channel):
    if channel == "faces":
        ops = {2: duet.Opportunity("face", 0, 0), 5: duet.Opportunity("face", 5, 0)}
        assert [law.actors(op) for op in ops.values()] == [
            (0, 1, 2, 3, 4),
            (0, 1, 5, 6, 15),
        ]
    else:
        ops = {h: event(law, (1, h), 1, "reserve") for h in LISTENERS}
    return ops


def match(law, channel):
    """Both orders. Keep all payees and require no earlier questions at a pending home."""
    offers = questions(law, channel)
    first = F(str(duet.OFFER_WEIGHTS[0])) / 60
    weight = F()
    for order in (LISTENERS, LISTENERS[::-1]):
        active = set()
        chance = F(1)
        for h in reversed(order):
            if channel == "faces":
                active.update([0, 1])
                mass = F(str(duet.OFFER_WEIGHTS[1])) / 12
            else:
                active.update(law.actors(offers[h]))
                mass = F(str(duet.OFFER_WEIGHTS[2])) / 60
            chance *= mass / touch(law, active)
        active.update([0, 1])
        weight += chance * first / touch(law, active)
    return weight


def witness(sim, op, listener, answer):
    """Branch on 1's answer. The listener's own answer and all other replies are summed."""
    homes = sim.actors(op)
    draw = [0] * len(homes)
    draw[homes.index(1)] = answer
    row, replies = sim.compare(op, Branch(draw))
    assert row["before"] == row["after"]
    assert row["outcome"] in ("stable", "waiting", "empty_reserve")
    assert [r["home"] for r in replies] == list(homes) and all(
        r["kind"] == "readiness" for r in replies
    )
    source = replies[homes.index(1)]
    local = replies[homes.index(listener)]
    assert source["answer"] == ("ready", "wait")[answer]
    return source["probabilities"][answer], np.array(local["probabilities"])


def follow(post, channel, listener_rate):
    """Joint probabilities in observer order 2,5. Include waits on all five-person questions."""
    ops = questions(post, channel)
    tables = []
    for order in (LISTENERS, LISTENERS[::-1]):
        table = np.zeros((2, 2))
        for answers in product(range(2), repeat=2):
            trial = deepcopy(post)
            p = 1.0
            for h in order:
                likelihood, local = witness(
                    trial, ops[h], h, answers[LISTENERS.index(h)]
                )
                check(local, [listener_rate, 1 - listener_rate])
                p *= likelihood
            table[answers] = p
        tables.append(table)
    check(tables[0], tables[1])
    check(tables[0].sum(), 1)
    return tables[0]


def later(graph, comparison, rate):
    start, op = strict.prepare(
        graph, tuple(comparison["inputs"]), comparison["predeclared_setting"], 0
    )
    table = np.empty((2, 3, 2, 2))
    for u, x in enumerate(PAIR):
        for v, z in enumerate(TAGS):
            trial = deepcopy(start)
            # Each sharp output replaces the ray, regardless of earlier noisy work labels.
            row, _ = trial.compare(op, Branch((0, 0, 0, 0, x, z)))
            assert (
                row["outcome"] == "strict"
                and row["after"] == comparison["strict_receipt"]["after"]
            )
            table[u, v] = follow(trial, "faces", rate)
            check(follow(trial, "empty_offers", rate), table[u, v])
    check(table[0], table[1])
    check(table[:, 0], table[:, 1])
    return table


def packets(sim, strict_event, channel):
    """One positive record with the two contacts in order. No replay weights in the packets."""
    trial = deepcopy(sim)
    trial.compare(strict_event, Branch((0, 0, 0, 0, 0, 4)))
    result = []
    tick = 1
    for h, op in questions(trial, channel).items():
        homes = trial.actors(op)
        draw = [int(i == 1 and h == 5) for i in homes]
        row, replies = trial.compare(op, Branch(draw))
        reports = {r["home"]: r["answer"] for r in replies}
        tick += int(reports[1] == "ready")
        assert row["before"] == row["after"]
        result.append(
            dict(
                listener=h,
                participants=list(homes),
                own_reply=reports[h],
                reply_at_1=reports[1],
                tick_at_1=tick,
                outcome=row["outcome"],
            )
        )
    return result


def visible(ray):
    return np.outer(ray[:3], ray[:3].conj()), np.linalg.norm(ray[3:]) ** 2


def closure(graph):
    """The two tags agree on T and on total D weight, for either analyser parity."""
    sim = duet.ExponentialRepair(np.ones(20, int), *graph)
    for home in range(20):
        a, b = duet.basis(home)[:, PAIR].T
        check(np.vdot(a, b), 0)
        for x, y in zip(visible(a), visible(b), strict=True):
            check(x, y)
    turns = 0
    for port, s in product(np.unique(sim.mesh.port), (-1, 1)):
        u = duet.pulse(port, s * pi / 6)
        check(u @ duet.DOUBLET, duet.DOUBLET @ u)
        check(u.conj().T @ u, np.eye(5))
        turns += 1
    for q2 in (6, 7, 8):
        sim.reserve2[0] = q2
        _, branches = sim.readiness_amplitudes(sim.store_levels(0))
        for m in branches:
            check(m[3], m[4])
    return dict(analysers=20, turns=turns, reserve2=[6, 7, 8])


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = duet.graph()
    source, reverse = [
        row for row in strict.verify()["comparisons"] if row["x_home"] == 0
    ]
    sim, first = strict.prepare(
        graph, tuple(source["inputs"]), source["predeclared_setting"], 0
    )
    ground, upper = (neutral(graph, j)["ready_0_6_both"] for j in (0, 4))
    p, q = ground[1][0], upper[1][0]  # Q=3.5 on the two source homes
    local = upper[0][0]  # Q=3 at the listeners
    table = later(graph, source, local)
    check(later(graph, reverse, local), table)
    arms = np.array([np.outer([r, 1 - r], [r, 1 - r]) for r in (p, q)])
    check(table[0, 0], arms.mean(axis=0))
    check(table[0, 2], arms[1])

    def condition(control, comparison=source):
        tags = np.asarray(comparison[control]["phase_joint"])[np.ix_(PAIR, TAGS)]
        check(tags.sum(), 1)
        if control == "ordinary":
            check(tags.sum(axis=1), [0.5, 0.5])
        return np.einsum("xz,xzij->xij", tags / tags.sum(axis=1)[:, None], table)

    observed = condition("ordinary")
    check(condition("ordinary", reverse), observed)
    eta = source["ordinary"]["xz"]
    for index, sign in enumerate((1, -1)):
        low = (1 + sign * eta) / 4
        check(observed[index], low * arms[0] + (1 - low) * arms[1])
    for control in ("removed_sign", "dephased"):
        null = condition(control)
        check(null[0], null[1])
        check(null[0], observed.mean(axis=0))
    gap = float(observed[0, 0, 0] - observed[1, 0, 0])
    assert gap < -0.09
    matches = {}
    for channel in ("faces", "empty_offers"):
        offers = match(sim, channel)
        probability = float(offers) * source["both_ready_probability"]
        matches[channel] = dict(
            offer_weight=str(offers),
            probability=probability,
            mean_signed_double_ready=probability * gap / 2,
            example=packets(sim, first, channel),
        )
    return dict(
        matches=matches,
        source_visibility=eta,
        ready_ground=p,
        ready_upper=q,
        listener_own_ready=local,
        by_tag_at_0=observed.tolist(),
        each_ready=observed[:, 0, :].sum(axis=1).tolist(),
        both_ready=observed[:, 0, 0].tolist(),
        by_tag_at_1={
            str(tag): r.tolist() for tag, r in zip(TAGS, table[0], strict=True)
        },
        controls=observed.mean(axis=0).tolist(),
        closure=closure(graph),
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Two-listener comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
