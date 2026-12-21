"""Two incoming signed transfers, one contact and two spendable receipts."""

from fractions import Fraction
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ORDERS = [a + "C" + b for a, b in product(("AB", "BA"), ("DE", "ED"))]
PATH = ((0, 1), (1, 2), (2, 9))


def opening(graph, left, right):
    loads = np.ones(20, int)
    loads[[0, 9]] += [left, right]
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.reserve2.fill(6)
    law.reserve2[[0, 1, 2, 9]] += 1
    law.energy2 = law.total()
    law.check()
    return law


def offer(law, word):
    """Sum intervening questions missing every home with an outstanding record."""
    active = set()
    weight = Fraction(1)
    for op in reversed(word):
        active.update(law.actors(op))
        kind = 0 if op.kind == "load" else 2
        weight *= Fraction(str(duet.OFFER_WEIGHTS[kind])) / 60 / touch(law, active)
    return weight


def replay(graph, left, right, move, order):
    law = opening(graph, left, right)
    cancel = move and left != right
    ops = dict(
        A=event(law, (0, 1), int((left < 0) == move)),
        B=event(law, (2, 9), int((right > 0) == move)),
        C=event(law, (1, 2), 0),
        D=event(law, (1, 5), 0, "reserve"),
        E=event(law, (2, 3), 0, "reserve"),
    )
    readers = dict(A=[0] * move, B=[9] * move, C=[1, 2] if cancel else [], D=[], E=[])
    reports = {}
    weights = {}
    for name in order:
        homes = readers[name]
        answers = ["ready", "ready"] + [3] * len(homes) + [4] * len(homes)
        row, read = law.compare(ops[name], recorded_choices=[dict(answer=a) for a in answers])
        assert [r["home"] for r in read[2:]] == homes * 2
        assert all(r["answer"] == a for r, a in zip(read, answers, strict=True))
        indexes = [0, 0] + [2] * len(homes) + [4] * len(homes)
        weights[name] = float(prod(r["probabilities"][k] for r, k in zip(read, indexes, strict=True)))
        assert weights[name] > 0
        reports[name] = row
    assert all(reports[k]["outcome"] == "odd" for k in "AB")
    c = reports["C"]
    assert c["before"]["load"] == [1 + move * s for s in (left, right)]
    assert c["before"]["reserve2"] == [7 - move] * 2
    assert c["outcome"] == ("strict" if cancel else "quiet")
    assert c["after"]["load"] == ([1, 1] if cancel else c["before"]["load"])
    assert c["after"]["reserve2"] == [7 - move + cancel] * 2
    seam = [reports[k]["after"]["electric"][0] for k in "ACB"]
    assert seam == [-left * move, -left * cancel, right * move]
    received = []
    for k in "DE":
        bill = reports[k]
        assert bill["before"]["reserve2"] == [7 - move + cancel, 6]
        assert bill["after"]["reserve2"] == [6, 7 - move + cancel]
        received.append(bill["after"]["reserve2"][1] - 6)
    return offer(law, [ops[k] for k in order]), dict(
        signs_0_9=[left, right],
        incoming_move=move,
        settings=[ops[k].choice for k in "ABCDE"],
        loads_1_2=[c[key]["load"] for key in ("before", "after")],
        reserve2_1_2=[c[key]["reserve2"] for key in ("before", "after")],
        contact=c["outcome"],
        seam_01_12_29=seam,
        received_halves_5_3=received,
        detector_weights=[weights[k] for k in "ABCDE"],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    edges = set(map(tuple, graph[0].pair.tolist()))
    neighbors = [{b if a == h else a for a, b in edges if h in (a, b)} for h in (0, 9)]
    assert (0, 9) not in edges and not neighbors[0] & neighbors[1] and set(PATH) <= edges
    arms = []
    offers = {}
    for left in (1, -1):
        for right, move in ((-left, True), (left, True), (-left, False)):
            answers = []
            for order in ORDERS:
                weight, row = replay(graph, left, right, move, order)
                assert weight == offers.setdefault(order, weight)
                answers.append(row)
            arm = answers[0]
            assert all(same(arm, other) for other in answers[1:])
            arm["branch_weight"] = float(sum(offers.values())) * prod(arm["detector_weights"])
            arms.append(arm)
    return dict(distance=3, offers={key: str(x) for key, x in offers.items()}, arms=arms)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Signed encounter changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
