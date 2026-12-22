"""Two like signs meet quietly and then move on disjoint paid contacts."""

from copy import deepcopy
from functools import lru_cache
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
BITS = tuple(product((0, 1), repeat=2))  # 0 is ready
PORTS = ((0, 1), (6, 15))
RAY = (np.eye(5)[0] + np.eye(5)[1]) / np.sqrt(2)
LOAD_WEIGHT = duet.OFFER_WEIGHTS[0] / 60
FACE_WEIGHT = duet.OFFER_WEIGHTS[1] / 12


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def preparation(graph, signs=(1, 1), rays=(RAY, RAY), extra=False):
    loads = np.ones(20, int)
    loads[[0, 6]] += signs
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.hands[[0, 6]] = rays
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[[0, 1, 6, 15]] += 1
    if extra:
        law.reserve2[[4, 16]] += 1
    law.energy2 = law.total()
    return law


def density(ray):
    return np.outer(ray, ray.conj())


def action_probability(replies, bits):
    return float(
        np.prod(
            [
                r["probabilities"][i]
                for r, i in zip(replies[: len(bits)], bits, strict=True)
            ]
        )
    )


def move_event(law, source, target):
    a, b = sorted((source, target))
    sign = int(law.load[source] - 1)
    assert sign in (-1, 1) and law.load[target] == 1
    choice = int((target == a) == (sign > 0))
    return event(law, (a, b), choice)


def address_order(law, lists):
    """Sum address probabilities over all linear extensions of two local lists."""
    sizes = tuple(map(len, lists))

    @lru_cache(None)
    def solve(i, j):
        if (i, j) == sizes:
            return 1.0
        pending = {
            h
            for arm, k in zip(lists, (i, j), strict=True)
            for op, _ in arm[k:]
            for h in law.actors(op)
        }
        total = float(touch(law, pending))
        value = 0.0
        for arm, k in enumerate((i, j)):
            if k < sizes[arm]:
                _, rate = lists[arm][k]
                value += rate / total * solve(i + int(arm == 0), j + int(arm == 1))
        return value

    return solve(0, 0)


def quiet(law, bit):
    """Check the native encounter instrument on the full pair operator."""
    op = event(law, (0, 6), bit)
    branches, record = pair_branches(law, op)
    assert record["outcome"] == "quiet" and record["before"] == record["after"]
    r = [law.readiness_amplitudes(law.store_levels(home))[1] for home in (0, 6)]
    turn = duet.pulse(int(law.mesh.port[op.index]), (2 * bit - 1) * pi / 6)
    for a, b in BITS:
        first = np.diag(r[0][a])
        second = np.diag(r[1][b])
        if a == b == 0:
            first = turn @ first
            second = turn.conj().T @ second
        check(branches[a, b], np.kron(first, second))
    before = law.hands[[0, 6]].copy()
    local = [turn @ (r[0][0] * before[0]), turn.conj().T @ (r[1][0] * before[1])]
    row, reports = law.compare(op, Branch((0, 0)))
    assert row["outcome"] == "quiet" and len(reports) == 2
    for i, home in enumerate((0, 6)):
        expected = local[i] / np.linalg.norm(local[i])
        check(density(law.hands[home]), density(expected))
    return op, action_probability(reports, (0, 0))


def exit_table(law, pairs=PORTS):
    """All two-answer masks on each separate departing contact, in both orders."""
    ops = [move_event(law, *pair) for pair in pairs]
    table = np.zeros((4, 4))
    for order in ((0, 1), (1, 0)):
        actual = np.zeros((4, 4))
        for i, j in product(range(4), repeat=2):
            indices = (i, j)
            trial = deepcopy(law)
            weight = 1.0
            for k in order:
                op = ops[k]
                bits = BITS[indices[k]]
                before = trial.reserve2.copy()
                row, replies = trial.compare(op, Branch(bits))
                weight *= action_probability(replies, bits)
                if bits == (0, 0):
                    assert row["outcome"] == "odd"
                    assert trial.load[pairs[k][0]] == 1 and trial.load[pairs[k][1]] != 1
                    assert (
                        row["before"]["electric"] == [0]
                        and abs(row["after"]["electric"][0]) == 1
                    )
                    assert int(before.sum() - trial.reserve2.sum()) == 2
                else:
                    assert row["outcome"] == "waiting" and row["before"] == row["after"]
            actual[i, j] = weight
        check(actual.sum(), 1)
        if order == (0, 1):
            table = actual
        else:
            check(actual, table)
    check(table, np.outer(table.sum(axis=1), table.sum(axis=0)))
    marginals = [table.sum(axis=1), table.sum(axis=0)]
    move = [float(m[0]) for m in marginals]
    own = [float(m[:2].sum()) for m in marginals]
    return dict(
        table=table.tolist(),
        move=move,
        own_ready=own,
        given_own_ready=[move[i] / own[i] for i in (0, 1)],
        both_given_own_ready=float(table[0, 0] / table[:2, :2].sum()),
        covariance=float(table[0, 0] - move[0] * move[1]),
    ), ops


def full_score(table, matched):
    t = np.asarray(table)
    hit = [
        float(t[1:, 1:].sum()),
        float(t[1:, 0].sum()),
        float(t[0, 1:].sum()),
        float(t[0, 0]),
    ]
    outcomes = [matched * p for p in hit]
    check(sum(hit), 1)
    return dict(
        matched=matched,
        moves_neither_second_first_both=outcomes,
        misses=1 - matched,
        both_per_opening=outcomes[-1],
        conditional_both=hit[-1],
        conditional_both_variance=hit[-1] * (1 - hit[-1]),
        per_opening_both_variance=outcomes[-1] * (1 - outcomes[-1]),
    )


def face_control(graph, sign):
    law = preparation(graph, signs=(sign, sign))
    faces = [duet.Opportunity("face", i, 0) for i in (0, 4)]
    source_probability = 1.0
    for home, op in zip((0, 6), faces, strict=True):
        axis = law.actors(op).index(home)
        before = law.hands[home].copy()
        ready, amplitude = law.readiness_amplitudes(law.store_levels(home))
        expected = amplitude[0] * before
        expected /= np.linalg.norm(expected)
        for others in product((0, 1), repeat=4):
            bits = list(others)
            bits.insert(axis, 0)
            trial = deepcopy(law)
            row, replies = trial.compare(op, Branch(bits))
            assert row["before"] == row["after"]
            check(density(trial.hands[home]), density(expected))
            check(replies[axis]["probabilities"][0], abs(before) ** 2 @ ready)
        _, replies = law.compare(op, Branch((0,) * 5))
        source_probability *= replies[axis]["probabilities"][0]
    response, moves = exit_table(law)
    address = address_order(
        law,
        [
            [(face, FACE_WEIGHT), (move, LOAD_WEIGHT)]
            for face, move in zip(faces, moves, strict=True)
        ],
    )
    return dict(
        ready_faces=source_probability,
        address_match=address,
        response=response,
        full=full_score(response["table"], address * source_probability),
    )


def encounter(graph, sign, bit):
    law = preparation(graph, signs=(sign, sign))
    op, pair_ready = quiet(law, bit)
    response, moves = exit_table(law)
    address = (
        LOAD_WEIGHT
        / float(touch(law, {0, 1, 6, 15}))
        * address_order(law, [[(move, LOAD_WEIGHT)] for move in moves])
    )
    return dict(
        setting=bit,
        encounter_ready=pair_ready,
        address_match=address,
        response=response,
        full=full_score(response["table"], address * pair_ready),
    )


def isolated_controls(graph, sign, bit, target):
    """One local odd hold exactly reproduces each local turn, with sign noted."""
    checks = []
    for i, (source, peer) in enumerate(((0, 6), (6, 0))):
        local_sign = (2 * bit - 1) * (1 if i == 0 else -1)
        signs = (local_sign, 0) if i == 0 else (0, local_sign)
        trial = preparation(graph, signs=signs)
        pair = tuple(sorted((source, peer)))
        holding = int((source == pair[0]) == (local_sign > 0))
        assert holding == bit
        addresses = LOAD_WEIGHT**2 / (
            float(touch(trial, {source, peer, PORTS[i][1]}))
            * float(touch(trial, set(PORTS[i])))
        )
        row, hold_replies = trial.compare(event(trial, pair, holding), Branch((0, 0)))
        assert row["outcome"] == "odd" and row["before"] == row["after"]
        movement = move_event(trial, *PORTS[i])
        result, replies = trial.compare(movement, Branch((0, 0)))
        assert result["outcome"] == "odd"
        assert sum(result["before"]["reserve2"]) - sum(result["after"]["reserve2"]) == 2
        assert abs(result["after"]["electric"][0]) == 1
        value = action_probability(replies, (0, 0))
        check(value, target["move"][i])
        # Both like signs present, but the counterpart's hand is now D.
        # The conditional later response on the tested side is unchanged.
        rays = (RAY, np.eye(5)[4]) if i == 0 else (np.eye(5)[4], RAY)
        spectator = preparation(graph, signs=(sign, sign), rays=rays)
        _, ready = quiet(spectator, bit)
        result, replies = spectator.compare(
            move_event(spectator, *PORTS[i]), Branch((0, 0))
        )
        assert result["outcome"] == "odd"
        assert sum(result["before"]["reserve2"]) - sum(result["after"]["reserve2"]) == 2
        spectator_value = action_probability(replies, (0, 0))
        check(spectator_value, value)
        checks.append(
            dict(
                home=source,
                isolated_sign=local_sign,
                same_sign=local_sign == sign,
                isolated_move=value,
                isolated_full=addresses
                * action_probability(hold_replies, (0, 0))
                * value,
                partner_upper_encounter_ready=ready,
                partner_upper_move=spectator_value,
                partner_upper_full=addresses * ready * spectator_value,
            )
        )
    return checks


def direction_control(graph, sign, bit, response):
    law = preparation(graph, signs=(sign, sign), extra=True)
    _, ready = quiet(law, bit)
    other, ops = exit_table(law, ((0, 4), (6, 16)))
    check(response["move"], other["move"])
    check(response["given_own_ready"], other["given_own_ready"])
    address = (
        LOAD_WEIGHT
        / float(touch(law, {0, 4, 6, 16}))
        * address_order(law, [[(op, LOAD_WEIGHT)] for op in ops])
    )
    return dict(
        other_contacts=[[0, 4], [6, 16]],
        response=other,
        full=full_score(other["table"], address * ready),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    rows = []
    for sign in (1, -1):
        separate = face_control(graph, sign)
        trials = [encounter(graph, sign, bit) for bit in (0, 1)]
        t = [np.array(r["response"]["table"]) for r in trials]
        check(trials[0]["full"]["matched"], trials[1]["full"]["matched"])
        merged = (t[0] + t[1]) / 2
        covariance = float(merged[0, 0] - merged.sum(axis=1)[0] * merged.sum(axis=0)[0])
        assert covariance < -1e-4
        clock_conditional = merged[:2, :2] / merged[:2, :2].sum()
        own_conditional = clock_conditional[0, 0]
        check(
            clock_conditional,
            np.outer(clock_conditional.sum(axis=1), clock_conditional.sum(axis=0)),
        )
        means = [merged.sum(axis=1)[0], merged.sum(axis=0)[0]]
        cov_variance = 0.0
        for i, j in product(range(4), repeat=2):
            centred = (int(i == 0) - means[0]) * (int(j == 0) - means[1])
            cov_variance += merged[i, j] * (centred - covariance) ** 2
        check(own_conditional, trials[0]["response"]["both_given_own_ready"])
        for r in trials:
            check(
                r["response"]["given_own_ready"],
                separate["response"]["given_own_ready"],
            )
            r["isolated_controls"] = isolated_controls(
                graph, sign, r["setting"], r["response"]
            )
            r["other_direction"] = direction_control(
                graph, sign, r["setting"], r["response"]
            )
        rows.append(
            dict(
                sign=sign,
                separate=separate,
                settings=trials,
                fair_setting=dict(
                    covariance=covariance,
                    covariance_fluctuation_scale=float(np.sqrt(cov_variance)),
                    both_given_own_ready=float(own_conditional),
                    clock_conditioned_table=clock_conditional.tolist(),
                    table=merged.tolist(),
                    full=full_score(merged, sum(r["full"]["matched"] for r in trials)),
                ),
            )
        )
    return dict(panels=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Paired exit comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
