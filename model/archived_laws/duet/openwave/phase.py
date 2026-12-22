"""Test transport of relative phase on Duet by crossing source and receiver preparations."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .row_04 import pulse

RECEIPT = Path(__file__).with_suffix(".json")
SIGNS = (1, -1)


def ray(sign):
    return np.array([0, 0, 0, 1, sign], complex) / np.sqrt(2)


def first_transfer():
    packet = pulse.ARCHIVE.read_bytes()
    if sha256(packet).hexdigest() != pulse.ARCHIVE_HASH:
        raise ValueError("Pulse archive mismatch")
    prefix = []
    for row in json.loads(gzip.decompress(packet))["actual"]["journal"]:
        prefix.append(row)
        if row["outcome"] == "transferred":
            assert row["homes"] == [0, 6] and row["local_ticks"] == [18, 26]
            return prefix
    raise ValueError("Missing transfer")


def prepare(graph, source, receiver, odd=False):
    loads = np.ones(20, int)
    if odd:
        loads[6], loads[13] = 0, 2
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[3]
    law.hands[0], law.hands[6] = ray(source), ray(receiver)
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[0] += 1
    if odd:
        law.reserve2[6] += 1
    law.energy2 = law.total()
    return law


def settled(graph, prefix, source, receiver):
    law = prepare(graph, source, receiver)
    plus = ray(1)
    turns = 0
    for row in prefix:
        event = duet.Opportunity(row["kind"], row["index"], row["choice"])
        actual, replies = law.compare(event, recorded_choices=row["quantum"])
        assert all(row[k] == v for k, v in actual.items())
        for a, b in zip(replies, row["quantum"], strict=True):
            assert a["kind"] == "readiness"
            np.testing.assert_allclose(a["probabilities"], b["probabilities"], rtol=0, atol=1e-12)
        if 6 in row["homes"] and row["outcome"] == "quiet":
            turn = duet.pulse(row["port"], row["angle"])
            plus = (turn if row["homes"][0] == 6 else turn.conj().T) @ plus
            turns += 1
    assert law.reserve2[6] == 7
    # A supplied terminal projector in the frame of receiver 6. No native
    # receiving-single analyser fires anywhere on the settled prefix.
    chance = abs(np.vdot(plus, law.hands[6])) ** 2
    np.testing.assert_allclose(chance, int(receiver == 1), atol=1e-12, rtol=0)
    return turns, round(float(chance), 12)


def odd_control(graph, source, receiver):
    # A different opening. Marginalise the native work answers exactly.
    mesh = graph[0]
    edge = mesh.pair.tolist().index([0, 6])
    event = duet.Opportunity("load", edge, 0)
    expected = abs((duet.pulse(int(mesh.port[edge]), -np.pi / 6) @ ray(source))[4]) ** 2
    marginal = 0.0
    weights = []
    for level in duet.LEVELS:
        law = prepare(graph, source, receiver, odd=True)
        choices = [{"answer": a} for a in ("ready", "ready", level, 4)]
        record, reports = law.compare(event, recorded_choices=choices)
        a, b, work, phase = reports
        assert record["outcome"] == "odd" and record["after"]["load"] == [0, 1]
        assert record["after"]["reserve2"] == [6, 6] and record["after"]["electric"] == [-1]
        assert work["kind"] == "work" and work["home"] == 6
        assert phase["kind"] == "phase" and phase["home"] == 6 and phase["analyser"] == "native"
        both = a["probabilities"][0] * b["probabilities"][0]
        weight = work["probabilities"][duet.LEVELS.index(level)]
        weights.append(weight)
        prob = phase["probabilities"][4]
        np.testing.assert_allclose(prob, expected, rtol=0, atol=1e-12)
        marginal += weight * prob
    np.testing.assert_allclose(sum(weights), 1, rtol=0, atol=1e-12)
    return round(both, 12), round(marginal, 12)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    prefix = first_transfer()
    cases = []
    for source, receiver in product(SIGNS, repeat=2):
        turns, plus = settled(graph, prefix, source, receiver)
        both, p4 = odd_control(graph, source, receiver)
        cases.append(
            dict(
                source=source,
                receiver=receiver,
                settled_supplied_plus=plus,
                odd_native_outcome_4_given_ready=p4,
            )
        )
    assert (
        abs(cases[0]["odd_native_outcome_4_given_ready"] - cases[2]["odd_native_outcome_4_given_ready"])
        > 0.4
    )
    return dict(
        pulse_sha256=pulse.ARCHIVE_HASH,
        prefix_comparisons=len(prefix),
        receiver_turns=turns,
        sender_tick=18,
        receiver_tick=26,
        odd_both_ready_given_offer=both,
        cases=cases,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Phase comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
