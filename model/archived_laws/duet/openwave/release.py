"""A free vacancy and double. Check reachability, local detection and the joint reading."""

from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .phase import SIGNS, ray

RECEIPT = Path(__file__).with_suffix(".json")


def opening(graph, halves=2):
    loads = np.ones(20, int)
    loads[0], loads[2] = 0, 2
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[3]
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[:halves] += 1
    law.energy2 = law.total()
    return law


def reachable(graph, halves):
    """Only reachability. Rates need the quantum replies, which are not lumped here."""
    law = opening(graph, halves)

    def key():
        return tuple(law.load), tuple(law.reserve2), tuple(law.electric)

    start = key()
    seen = {start}
    queue = deque([start])
    parents = defaultdict(set)
    exits = set()
    options = [
        duet.Opportunity(kind, index, choice)
        for kind, n, b in (("load", 30, 2), ("reserve", 30, 2), ("face", 12, 5))
        for index, choice in product(range(n), range(b))
    ]
    while queue:
        state = queue.popleft()
        for event in options:
            law.load[:], law.reserve2[:], law.electric[:] = state
            result = law.apply(event)
            # On every reachable load event, track where the vacancy hand
            # goes and whether a receiving-single detector can read it.
            if event.kind == "load" and 0 in result["before"]["load"]:
                before = result["before"]["load"]
                after = result["after"]["load"]
                moved = before[0] != after[0]
                destination = before.index(0) ^ int(moved)
                if result["outcome"] == "strict":
                    assert before[destination] == 2 and after[destination] == 1
                else:
                    assert after[destination] == 0
            if result["outcome"] == "strict":
                assert np.all(law.load == 1) and law.electric @ law.electric == 2
                assert sum(law.reserve2 - duet.MINIMUM2) == halves
                exits.add(state)
                continue
            assert sorted(law.load) == [0] + [1] * 18 + [2]
            assert law.electric @ law.electric <= 1
            after = key()
            if after != state:
                parents[after].add(state)
            if after not in seen:
                seen.add(after)
                queue.append(after)
    distance = {s: 1 for s in exits}
    queue.extend(exits)
    while queue:
        here = queue.popleft()
        for s in parents[here]:
            if s not in distance:
                distance[s] = distance[here] + 1
                queue.append(s)
    assert len(distance) == (len(seen) if halves == 2 else 0)
    return dict(
        available_halves=halves,
        pre_cancellation_configurations=len(seen),
        one_step_to_strict=len(exits),
        can_reach_strict=len(distance),
        longest_shortest_path_in_actions=max(distance.values(), default=None),
    )


def touch(law, sites):
    """Probability that one proposal touches the specified homes."""
    edges = sum(bool(sites.intersection(pair)) for pair in law.mesh.pair)
    faces = sum(bool(sites.intersection(face)) for face in law.face_homes)
    load, face, reserve = (F(str(x)) for x in duet.OFFER_WEIGHTS)
    return (load + reserve) * edges / 30 + face * faces / 12


def word(graph, sender, partner, last_choice):
    law = opening(graph)
    law.hands[0] = ray(sender)
    law.hands[2] = ray(partner)
    oriented = F(str(duet.OFFER_WEIGHTS[0])) / 60
    first = oriented / touch(law, {0, 1, 2})
    second = oriented / touch(law, {1, 2})
    weight = float(first * second)
    prediction = ray(sender)
    # Each recorded choice below evaluates a Kraus branch, not an instruction
    # to the released process. Unused analyser outcomes are summed out.
    for a, b, choice, answers in [(0, 1, 1, [3, 4]), (1, 2, last_choice, [3, 3, 4, 4])]:
        edge = law.mesh.pair.tolist().index([a, b])
        event = duet.Opportunity("load", edge, choice)
        settings = [{"answer": answer} for answer in ["ready", "ready", *answers]]
        result, reports = law.compare(event, recorded_choices=settings)
        assert result["outcome"] == ("odd" if a == 0 else "strict")
        assert result["before"]["electric"] == [0] and result["after"]["electric"] == [1]
        weight *= reports[0]["probabilities"][0] * reports[1]["probabilities"][0]
        prediction = duet.pulse(result["port"], result["angle"]) @ prediction
        if a == 0:
            assert result["after"]["load"] == [1, 0] and result["after"]["reserve2"] == [6, 6]
            assert all(rep["home"] == 0 for rep in reports[2:])
        else:
            assert result["after"]["load"] == [1, 1] and result["after"]["reserve2"] == [7, 7]
            last = reports[-1]
            assert last["home"] == 2 and last["kind"] == "phase" and last["analyser"] == "native"
            p4 = last["probabilities"][4]
            np.testing.assert_allclose(p4, abs(prediction[4]) ** 2, atol=1e-12, rtol=0)
    return weight, p4


def first_receiver(graph, results):
    """All histories. At 2's first question score strict 1-2, choice 0, phase 4."""
    law = opening(graph)
    t = touch(law, {2})
    assert t == F(11, 80)
    x = F(13, 1200)
    assert duet.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    # The doublet rotation axes in the readiness basis, with a,b positive.
    a, b = duet.ports.M[1, 0], -duet.ports.M[1, 1]
    np.testing.assert_allclose(duet.FRAME[3:, 3:], np.eye(2), rtol=0, atol=1e-12)
    np.testing.assert_allclose(duet.ports.M[:2], [[0, a, -b], [a, -b, 0]], rtol=0, atol=1e-12)
    c, s = np.sqrt(3) / 2, 0.5
    vx, vy, vz = c + (1 - c) * a * a, -(1 - c) * a * b, s * b
    contrast = c * vz + s * a * vx + (1 - c) * (-b) * (a * vy - b * vz)
    np.testing.assert_allclose(results[-1, 0][1] - results[1, 0][1], contrast, rtol=0, atol=1e-12)
    # a²=(1+1/√5)/2, b²=(1−1/√5)/2, c²=3/4. Drop the positive last term.
    assert F(446, 1000) ** 2 < F(1, 5) < F(448, 1000) ** 2
    assert F(85, 100) ** 2 < (1 + F(446, 1000)) / 2 and F(52, 100) ** 2 < (1 - F(448, 1000)) / 2
    assert F(86, 100) ** 2 < F(3, 4) < F(87, 100) ** 2
    assert (F(86, 100) * F(137, 100) + F(13, 100) * F(85, 100) ** 3) / 2 > F(3, 5)
    ratio = t * t / ((t + 2 * x + F(1, 100)) * (t + 2 * x))
    # U=x²(pq)²/t² and pq>.9 from the single-pulse certificate.
    gap = (F(8, 5) * ratio - 1) * (x * F(9, 10) / t) ** 2
    assert gap > F(6, 10000)
    return dict(
        first_touch=str(t),
        one_oriented_load=str(x),
        clean_contrast=round(float(contrast), 12),
        clean_fraction_of_upper_bound=str(ratio),
        unconditional_probability_gap_lower="6/10000",
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    results = {}
    for sender, partner, choice in product(SIGNS, SIGNS, (0, 1)):
        weight, p4 = word(graph, sender, partner, choice)
        if (sender, choice) in results:
            np.testing.assert_allclose(results[sender, choice], (weight, p4), rtol=0, atol=1e-12)
        results[sender, choice] = (weight, p4)
    rows = []
    totals = []
    for sign in SIGNS:
        probabilities = [results[sign, k][1] for k in (0, 1)]
        total = sum(np.prod(results[sign, k]) for k in (0, 1))
        totals.append(float(total))
        rows.append(
            dict(
                source=sign,
                p4_by_last_choice=[round(v, 12) for v in probabilities],
                joint_event_and_outcome4=round(float(total), 12),
            )
        )
    gap = abs(totals[0] - totals[1])
    assert gap > 0.0005
    return dict(
        first_two_matching_reports_probability=round(2 * weight, 12),
        cases=rows,
        absolute_gap=round(gap, 12),
        receiver_only=first_receiver(graph, results),
        reachability=[reachable(graph, n) for n in (1, 2)],
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Free vacancy result changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
