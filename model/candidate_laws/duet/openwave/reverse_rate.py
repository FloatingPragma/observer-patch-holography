"""Read the cost of an odd handoff from forward and refund opportunities."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .pair_energy import BOTH, compare, neutral
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PAIR = (0, 6)
E = np.eye(5, dtype=complex)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def opening(graph, sign, ray):
    loads = np.ones(20, int)
    loads[0] += sign
    sim = d.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[list(PAIR)] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = E[4]
    sim.hands[0] = ray
    sim.check()
    return sim


def opportunity(sim, bit, source, v):
    """Score at the two next local questions. Retain holds, waits and misses."""
    target = 1 - source
    assert sim.load[PAIR[source]] != 1 and sim.load[PAIR[target]] == 1
    masks = np.zeros((2, 2))
    for setting, i, j in product(range(2), repeat=3):
        trial = deepcopy(sim)
        row, reports = trial.compare(event(sim, PAIR, setting), Branch((i, j)))
        joint = reports[0]["probabilities"][i] * reports[1]["probabilities"][j]
        masks[i, j] += joint / 2
        moved = row["before"]["load"] != row["after"]["load"]
        assert moved == (setting == bit and not (i or j))
        assert row["outcome"] == ("waiting" if i or j else "odd")
    check(masks.sum(), 1)
    # A separate reserve setting measures each first-question marginal.
    _, reports = deepcopy(sim).compare(event(sim, PAIR, 0, "reserve"), Branch((0, 0)))
    ready = [r["probabilities"][0] for r in reports]
    check(masks, np.outer([ready[0], 1 - ready[0]], [ready[1], 1 - ready[1]]))
    # Independently sum all terminal work and phase labels on the moving bit.
    branches, _ = pair_branches(sim, event(sim, PAIR, bit))
    ray = np.kron(*sim.hands[list(PAIR)])
    accepted = sum(
        np.linalg.norm(k @ ray) ** 2 for key, k in branches.items() if key[:2] == (0, 0)
    )
    check(accepted, masks[0, 0])
    hit = float(v * accepted)
    one = float(masks[1, 0] + masks[0, 1])
    check(hit / ready[source], v * ready[target])
    return dict(
        ready=ready,
        move=hit,
        hold=hit,
        waits=2 * v * (1 - accepted),
        other=1 - 2 * v,
        per_holder_ready=hit / ready[source],
        waits_on_shared_load=[float(masks[0, 0]), one, float(masks[1, 1])],
        home_0_waited_given_one=float(masks[1, 0] / one),
    )


def paid(sim, bit, tag):
    trial = deepcopy(sim)
    row, weight = compare(trial, "load", 0, 6, bit, BOTH + (3, tag))
    before, after = row["before"], row["after"]
    assert row["outcome"] == "odd" and before["load"] != after["load"]
    cost = (sum(before["reserve2"]) - sum(after["reserve2"])) / 2
    assert cost == after["electric"][0] ** 2 - before["electric"][0] ** 2
    check(after["reserve2"], np.asarray(before["reserve2"][::-1]) - cost)
    return trial, weight, cost


def panel(graph, sign, phase, v, beta, material):
    sim = opening(graph, sign, (E[0] + phase * E[1]) / sqrt(2))
    bit = int(sign < 0)
    forward = opportunity(sim, bit, 0, v)
    arms = []
    final = None
    for tag in (4, 0, 3):
        away, weight, cost = paid(sim, bit, tag)
        reverse = opportunity(away, 1 - bit, 1, v)
        done, returned, refund = paid(away, 1 - bit, 4)
        assert cost == -refund == 1 and not np.any(done.electric)
        check(done.reserve2, sim.reserve2)
        check(done.load, sim.load)
        again = opportunity(done, bit, 0, v)
        if final is not None:
            assert same(final, again)
        final = again
        raw = log(reverse["per_holder_ready"] / forward["per_holder_ready"]) / beta
        offset = 0.0 if tag == 4 else log(material) / beta
        inferred = 2 * (raw - offset)
        check(inferred, cost)
        check(
            log(again["per_holder_ready"] / reverse["per_holder_ready"]) / beta,
            refund / 2 - offset,
        )
        check(again["per_holder_ready"], forward["per_holder_ready"])
        check(
            log(reverse["move"] / forward["move"]) / beta,
            raw + log(reverse["ready"][1] / forward["ready"][0]) / beta,
        )
        arms.append(
            dict(
                tag=tag,
                launch=v * weight,
                complete=v * v * weight * returned,
                measured_cost=cost,
                refund=refund,
                reverse=reverse,
                log_ratio_over_beta=raw,
                peer_contribution=offset,
                inferred_cost=inferred,
            )
        )
    assert arms[0]["log_ratio_over_beta"] > 0 > arms[1]["log_ratio_over_beta"]
    assert same(arms[1]["reverse"], arms[2]["reverse"])
    return dict(sign=sign, phase=phase, forward=forward, arms=arms, restored=final)


def fixed_yield(graph, sign, v):
    """Swap the two sharp rate mixtures, keeping the cost and wait total law."""
    bit = int(sign < 0)
    sim = opening(graph, sign, E[4])
    op = event(sim, PAIR, bit)
    turn = d.pulse(sim.mesh.port[op.index], -sign * pi / 6)
    _, (ready, _) = sim.readiness_amplitudes(sim.store_levels(0))
    matched = (turn.conj().T @ (E[0] + E[3])) / ready
    rows = []
    for ray, tag in ((matched / np.linalg.norm(matched), 4), (E[4], 0)):
        away, weight, cost = paid(opening(graph, sign, ray), bit, tag)
        assert cost == 1
        trial = opportunity(away, 1 - bit, 1, v)
        launch = v * weight
        rows.append(
            dict(
                tag=tag,
                launch=launch,
                reverse=trial,
                one_wait_per_opening=launch * 2 * v * trial["waits_on_shared_load"][1],
            )
        )
    a, b = [r["reverse"] for r in rows]
    check(a["ready"], b["ready"][::-1])
    check(a["waits_on_shared_load"], b["waits_on_shared_load"])
    check(a["move"], b["move"])
    check(a["home_0_waited_given_one"] + b["home_0_waited_given_one"], 1)
    assert a["home_0_waited_given_one"] < 0.25
    return dict(sign=sign, arms=rows)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    sim = opening(graph, 1, E[4])
    factor = Fraction(str(d.OFFER_WEIGHTS[0])) / 60 / touch(sim, set(PAIR))
    assert factor == Fraction(13, 250)
    v = float(factor)
    upper = neutral(graph, 4)
    beta = upper["log_ready_ratio"]
    high = upper["ready_0_6_both"][0][0]
    low = neutral(graph, 0)["ready_0_6_both"][0][0]
    material = (low + high) / (2 * high)
    panels = [
        panel(graph, s, t, v, beta, material) for s, t in product((1, -1), repeat=2)
    ]
    for a, b in (panels[:2], panels[2:]):
        assert same(a["forward"], b["forward"])
        for x, y in zip(a["arms"], b["arms"], strict=True):
            assert abs(x["reverse"]["move"] - y["reverse"]["move"]) > 0.0001
            check(x["reverse"]["per_holder_ready"], y["reverse"]["per_holder_ready"])
    return dict(
        setting=v,
        beta=beta,
        upper=high,
        ground=low,
        material_ratio=material,
        panels=panels,
        fixed_yield=[fixed_yield(graph, s, v) for s in (1, -1)],
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Reverse transfer comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
