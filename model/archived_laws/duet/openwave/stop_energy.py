"""Calorimetry after a marked transit and strict repair on the native Duet rule."""

from copy import deepcopy
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def opening(graph, sign, hand, charged=False):
    loads = np.ones(20, int)
    loads[0], loads[4 if charged else 10] = 1 + sign, 1 - sign
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.hands[0] = np.eye(5)[hand]
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[[0, 4, 6] if charged else [0, 6, 15]] += 1
    law.reserve2[6 if charged else 0] += 1
    law.energy2 = law.total()
    return law


def move(law, source, target, sign):
    a, b = sorted((source, target))
    choice = int((target == a) == (sign > 0))
    return event(law, (a, b), choice)


def read_branch(law, op, keys):
    record, replies = law.compare(op, Branch(keys))
    assert len(replies) == len(keys)
    chance = float(
        np.prod([r["probabilities"][i] for r, i in zip(replies, keys, strict=True)])
    )
    assert chance > 0
    return record, replies, chance


def address(law, op, pending):
    weight = duet.OFFER_WEIGHTS[0 if op.kind == "load" else 2] / 60
    return weight / float(touch(law, pending))


def prefix(graph, sign, hand, word, charged=False):
    law = opening(graph, sign, hand, charged)
    plan = [(move(law, 0, 6, sign), (0, 0, 2, 4), "odd")]
    if charged:
        plan.append((move(law, 4, 0, -sign), (0, 0, 2, 4), "odd"))
        stop = event(law, (0, 6), 0)
        payees = ((0, 1), (6, 16))
        receiver = 0  # originally the other sign, receives traveller from 6
    else:
        for symbol in word:
            # Use the written contact with the original home in all three
            # arms. The holding choice is allowed because reversal refunds.
            op = event(law, (0, 6), int(sign < 0))
            if symbol == "H":
                plan.append((op, (0, 0), "odd"))
            else:
                plan.append((op, (1, int(symbol == "W")), "waiting"))
        plan.append((move(law, 6, 15, sign), (0, 0, 2, 4), "odd"))
        stop = event(law, (10, 15), 0)
        payees = ((10, 14), (15, 5))
        receiver = 10
    pending = {h for pair in payees for h in pair}
    initial = law.reserve2.copy()
    weight = 1.0
    paid = 0
    edge_control = None
    for i, (op, keys, expected) in enumerate(plan):
        active = pending | {h for future, _, _ in plan[i:] for h in law.actors(future)}
        factor = address(law, op, active)
        row, _, chance = read_branch(law, op, keys)
        assert row["outcome"] == expected
        debit = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
        assert debit == (2 if i == 0 or i == len(plan) - 1 else 0)
        paid += debit
        weight *= factor * chance
        if charged and i == 0:
            calibration = deepcopy(law)
            refund, _, chance_refund = read_branch(
                calibration, move(calibration, 6, 0, sign), (0, 0, 2, 4)
            )
            assert refund["outcome"] == "odd"
            edge_control = dict(
                debit=(
                    sum(refund["before"]["reserve2"]) - sum(refund["after"]["reserve2"])
                )
                / 2,
                before=refund["before"]["electric"][0],
                after=refund["after"]["electric"][0],
                positive_branch=chance_refund,
            )
    if not charged:
        loads = np.ones(20, int)
        loads[15] += sign
        calibration = duet.ExponentialRepair(loads, *graph)
        calibration.hands[:] = np.eye(5)[4]
        calibration.reserve2[:] = duet.MINIMUM2
        calibration.reserve2[[10, 15]] += 1
        calibration.energy2 = calibration.total()
        paid_move, _, chance = read_branch(
            calibration, move(calibration, 15, 10, sign), (0, 0, 2, 4)
        )
        assert paid_move["outcome"] == "odd"
        edge_control = dict(
            debit=(
                sum(paid_move["before"]["reserve2"])
                - sum(paid_move["after"]["reserve2"])
            )
            / 2,
            before=paid_move["before"]["electric"][0],
            after=paid_move["after"]["electric"][0],
            positive_branch=chance,
        )
    assert paid == 4 and law.reserve2.sum() == 120
    assert law.electric @ law.electric == 2
    assert sum(initial) - law.reserve2.sum() == 4
    return (
        law,
        stop,
        payees,
        receiver,
        weight,
        address(law, stop, pending),
        edge_control,
    )


def payout_word(law, donor, payee, halves):
    trial = deepcopy(law)
    pair = tuple(sorted((donor, payee)))
    op = event(trial, pair, int(donor == pair[1]), "reserve")
    probabilities = []
    for i in range(halves + 1):
        row, replies, chance = read_branch(trial, op, (0, 0))
        assert row["outcome"] == ("transferred" if i < halves else "empty_reserve")
        probabilities.append(chance * duet.OFFER_WEIGHTS[2] / 60)
    assert trial.reserve2[donor] == 6 and trial.reserve2[payee] == 6 + halves
    recipient_ready = replies[pair.index(payee)]["probabilities"][0]
    predicted = np.exp(-duet.BETA * (3 + halves / 2 - duet.GAMMA))
    check(recipient_ready, predicted)
    return probabilities, recipient_ready


def payout(law, payees, halves):
    """Sum every interleaving of the two local payment lists and empty checks."""
    first, p0 = payout_word(law, *payees[0], halves)
    second, p1 = payout_word(law, *payees[1], halves)
    n = halves + 1
    both = float(touch(law, set(payees[0] + payees[1])))
    left = float(touch(law, set(payees[0])))
    right = float(touch(law, set(payees[1])))

    @lru_cache(None)
    def paths(i, j):
        if i == n:
            return float(np.prod(np.array(second[j:]) / right))
        if j == n:
            return float(np.prod(np.array(first[i:]) / left))
        return first[i] / both * paths(i + 1, j) + second[j] / both * paths(i, j + 1)

    return paths(0, 0), [p0, p1]


def stop(graph, sign, hand, word, charged=False):
    law, op, payees, receiver, launch, strict_address, edge_control = prefix(
        graph, sign, hand, word, charged
    )
    actors = law.actors(op)
    axis = actors.index(receiver)
    branches, row = pair_branches(law, op)
    assert row["outcome"] == "strict"
    added = (sum(row["after"]["reserve2"]) - sum(row["before"]["reserve2"])) / 2
    e0, e1 = row["before"]["electric"][0], row["after"]["electric"][0]
    field = e1**2 - e0**2
    assert edge_control["debit"] == field and (
        edge_control["before"],
        edge_control["after"],
    ) == (e0, e1)
    assert added + field == 2
    halves = int(added)  # equal per-end credits in units of a half
    assert halves == (3 if charged else 1)
    after = deepcopy(law)
    after.apply(op)
    assert after.reserve2[list(actors)].tolist() == [6 + halves, 6 + halves]
    assert np.all(after.load == 1)
    assert after.electric @ after.electric == 2 + field
    pair = np.kron(*law.hands[list(actors)])
    joint = np.zeros((3, 3, 5, 5))
    for key, K in branches.items():
        if key[:2] == (0, 0):
            joint[key[2:]] = np.linalg.norm(K @ pair) ** 2
    mass = joint.sum()
    joint /= mass
    # Work at the destination of the traveller, summing all other labels.
    work = joint.sum(axis=(1 - axis, 2, 3))
    weights = (work - (1 - duet.STRENGTH) / 3) / duet.STRENGTH
    check(weights.sum(), 1)
    score = float(weights @ [0, 1, duet.GAMMA])
    payment = payment_work0 = 0.0
    readiness = None
    for i, j in product(range(5), repeat=2):
        block = joint[:, :, i, j]
        if block.sum() < 1e-14:
            continue
        a, b = np.unravel_index(np.argmax(block), block.shape)
        keys = (0, 0, int(a), int(b), i, j)
        trial = deepcopy(law)
        record, _, chance = read_branch(trial, op, keys)
        assert record["outcome"] == "strict"
        check(chance, mass * block[a, b])
        np.testing.assert_array_equal(trial.reserve2, after.reserve2)
        actual, p = payout(trial, payees, halves)
        if readiness is not None:
            check(readiness, p)
        readiness = p
        payment += block.sum() * actual
        payment_work0 += (
            block[0, :].sum() if axis == 0 else block[:, 0].sum()
        ) * actual
    traveller = actors[1 - axis]
    p_ready, _ = law.readiness_amplitudes(law.store_levels(traveller))
    pre_ready = float(abs(law.hands[traveller]) ** 2 @ p_ready)
    weight = launch * strict_address * mass
    return dict(
        sign=sign,
        hand=hand,
        prefix=word,
        charged=charged,
        own_ready_transit=None if charged else 1 + word.count("R") + word.count("H"),
        own_questions_transit=None if charged else len(word) + 1,
        launch_match=launch,
        strict_before_tags=float(weight),
        traveller_stop_ready=pre_ready,
        incoming_edge=e0,
        outgoing_edge=e1,
        field_change=field,
        independent_odd_edge=edge_control,
        reserve_gain=added,
        corrected_work=added + field,
        earlier_paid=2,
        global_reserve_change=added - 2,
        work_tags=work.tolist(),
        inferred_hand_score=score,
        both_payouts_and_empty=payment,
        work0_given_payouts=payment_work0 / payment,
        per_opening_payouts=float(weight * payment),
        each_receiver_halves=halves,
        receiver_empty_question_readiness=readiness,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    rows = []
    for sign in (1, -1):
        for word in ("", "RRRR", "WWWW", "HHHH"):
            rows.append(stop(graph, sign, 0, word))
        rows.append(stop(graph, sign, 4, "RRRR"))
        rows.append(stop(graph, sign, 0, "", charged=True))
    for start in (0, 6):
        fast, ready, wait, hold, upper, refund = rows[start : start + 6]
        assert fast["own_ready_transit"] == wait["own_ready_transit"]
        assert ready["own_ready_transit"] == hold["own_ready_transit"]
        assert abs(fast["inferred_hand_score"] - wait["inferred_hand_score"]) > 0.001
        assert abs(ready["inferred_hand_score"] - hold["inferred_hand_score"]) > 0.001
        assert all(r["corrected_work"] == 2 for r in rows)
        check(upper["inferred_hand_score"], duet.GAMMA)
        assert refund["reserve_gain"] == 3
    return dict(rows=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Stop energy comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
