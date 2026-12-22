"""Heading on the first ready tick after a signed handoff in Duet."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from .pair_energy import compare
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PEERS = (0, 15, 16)
STAR = {6, *PEERS}
SETTING = Fraction(str(duet.OFFER_WEIGHTS[0])) / 60
BASIS = np.eye(5, dtype=complex)


def launch(graph, sign, phase, tag, price16):
    loads = np.ones(20, int)
    loads[0] += sign
    law = duet.ExponentialRepair(loads, *graph)
    law.reserve2.fill(6)
    law.reserve2[[0, 6, 15, 16]] = [8, 8, 7, price16]
    law.energy2 = law.total()
    law.hands[:] = BASIS[4]
    if phase:
        law.hands[0] = (BASIS[0] + phase * BASIS[1]) / np.sqrt(2)
    row, prob = compare(law, "load", 0, 6, int(sign < 0), ("ready", "ready", 3, tag))
    assert row["after"] == dict(load=[1, 1 + sign], reserve2=[7, 7], electric=[-sign])
    return law, prob


def read_tick(law):
    """All load settings on 6's tick. Sum over any later detector outcomes."""
    factor = float(SETTING / touch(law, {6}))
    status = dict(hold=0.0, refused=0.0, peer_wait=0.0, other_questions=1 - 6 * factor)
    moved, held = np.zeros(3), np.zeros(3)
    ready = []
    for (index, home), bit, wait in product(enumerate(PEERS), range(2), range(2)):
        pair = tuple(sorted((6, home)))
        draw = Branch([wait if j == home else 0 for j in pair])
        row, reports = deepcopy(law).compare(event(law, pair, bit), draw)
        ready.append(reports[pair.index(6)]["probabilities"][0])
        weight = factor * reports[pair.index(home)]["probabilities"][wait]
        if wait:
            assert row["outcome"] == "waiting"
            status["peer_wait"] += weight
        elif row["outcome"] == "insufficient_reserve":
            status["refused"] += weight
        elif row["before"] == row["after"]:
            assert row["outcome"] == "odd"
            held[index] += weight
            status["hold"] += weight
        else:
            assert row["outcome"] == "odd"
            assert row["after"]["load"][pair.index(6)] == 1
            assert row["after"]["reserve2"] == ([8, 8] if home == 0 else [6, 6])
            moved[index] += weight
    # Every nonload setting keeps the sign in place. Replies off 6 are summed.
    for kind, addresses, count in (("reserve", 30, 2), ("face", 12, 5)):
        for i, bit in product(range(addresses), range(count)):
            op = duet.Opportunity(kind, i, bit)
            actors = law.actors(op)
            if 6 in actors:
                row, reports = deepcopy(law).compare(op, Branch([0] * len(actors)))
                assert row["before"]["load"] == row["after"]["load"]
                ready.append(reports[actors.index(6)]["probabilities"][0])
    assert len(ready) == 12 + 6 + 15 and max(ready) - min(ready) < 1e-12
    np.testing.assert_allclose(moved, held, rtol=0, atol=1e-12)
    assert abs(sum(status.values()) + sum(moved) - 1) < 1e-12
    return moved, status


def arm(graph, sign, phase, tag=4, price16=7):
    law, tagged = launch(graph, sign, phase, tag, price16)
    moved, other = read_tick(law)
    alpha = float(touch(law, {6}) / touch(law, STAR))
    markers = prod(2 * SETTING / touch(law, {6, *PEERS[i:]}) for i in range(3))
    ready = law.readiness_amplitudes(law.store_levels(6))[0]
    pop = abs(law.hands[6]) ** 2
    first = float(pop @ ready)
    matched = float(SETTING / touch(law, STAR) * markers) * tagged
    matched *= float(pop @ (alpha * ready / (1 - alpha * (1 - ready))))

    # A real wait at 6 filters 0 too. Keep both peer replies and re-read all directions.
    after = np.zeros(3)
    for answer in (0, 1):
        trial = deepcopy(law)
        row, reports = trial.compare(event(trial, (0, 6), 0), Branch([answer, 1]))
        assert row["outcome"] == "waiting"
        assert abs(reports[1]["probabilities"][0] - first) < 1e-12
        after += reports[0]["probabilities"][answer] * read_tick(trial)[0]
    np.testing.assert_allclose(after, moved, rtol=0, atol=1e-12)
    return dict(
        sign=sign,
        launch_ray={1: "plus", -1: "minus", 0: "upper"}[phase],
        phase_tag_at_0=tag,
        reserve2_at_16=price16,
        next_question_ready=first,
        move_to_0_15_16=moved.tolist(),
        no_move=other,
        matched_probability=matched,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    common = [arm(graph, sign, phase) for sign, phase in product((1, -1), (1, -1, 0))]
    for row in common:
        assert same(row["move_to_0_15_16"], common[0]["move_to_0_15_16"])
        assert same(row["no_move"], common[0]["no_move"])
    assert common[0]["next_question_ready"] - common[1]["next_question_ready"] > 0.02
    assert common[2]["next_question_ready"] - common[0]["next_question_ready"] > 0.1
    reference = common[0]["move_to_0_15_16"]
    assert max(reference) - min(reference) < 1e-12
    peer = arm(graph, 1, 1, tag=0)
    blocked = arm(graph, 1, 1, price16=6)
    for control in (peer, blocked):
        assert same(control["next_question_ready"], common[0]["next_question_ready"])
    rates = peer["move_to_0_15_16"]
    assert rates[0] < reference[0] - 0.005 and same(rates[1:], reference[1:])
    assert same(blocked["move_to_0_15_16"], [*reference[:2], 0.0])
    return dict(common=common, peer_control=peer, price_control=blocked)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Direction comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
