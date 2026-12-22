"""A native receiver readiness clock on a transported signed load."""

from copy import deepcopy
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
BASIS = np.eye(5, dtype=complex)
DIRECT = ((0, 6, 1),)
RELAY = ((0, 1, 4), (1, 2, 5))


def open_release(graph, charge, ray, receiver, receiver_level):
    loads = np.ones(20, int)
    loads[0] = 1 + charge
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = BASIS[:, 4]
    law.hands[0] = ray
    law.hands[receiver] = BASIS[:, receiver_level]
    law.check()
    return law


def setting_probability(law, word):
    """Match each participant's own initial questions until its last listed event."""
    remaining = set()
    result = 1.0
    for op in reversed(word):
        remaining.update(law.actors(op))
        result *= (duet.OFFER_WEIGHTS[0] / 60) / float(touch(law, remaining))
    return result


def terminal_read(law, receiver):
    """The read at the next own question; compare all three native kinds."""
    peer = {6: 16, 2: 9}[receiver]
    possible = [event(law, (receiver, peer), 0, kind) for kind in ("load", "reserve")]
    face = next(k for k, homes in enumerate(law.face_homes) if receiver in homes)
    possible.append(duet.Opportunity("face", face, 0))
    probabilities = []
    for op in possible:
        trial = deepcopy(law)
        _, answers = trial.compare(op, Branch((0,) * len(trial.actors(op))))
        meter = next(r for r in answers if r["home"] == receiver and r["kind"] == "readiness")
        probabilities.append(meter["probabilities"][0])
    np.testing.assert_allclose(probabilities, probabilities[0], atol=1e-12, rtol=0)
    return probabilities[0]


def native(graph, charge, ray, route, prefixes, receiver_level=4, hold=False):
    receiver = route[-1][1]
    law = open_release(graph, charge, ray, receiver, receiver_level)
    word = []
    ticks = []
    receipts = []
    weight = 1.0
    first_ready = None
    for segment, (source, target, helper) in enumerate(route):
        count = 0
        for symbol in prefixes[segment]:
            op = event(law, tuple(sorted((source, helper))), 0)
            draw = [1, 1]
            own = law.actors(op).index(source)
            draw[own] = int(symbol == "W")
            row, replies = law.compare(op, Branch(draw))
            assert row["outcome"] == "waiting" and row["before"] == row["after"]
            first_ready = replies[own]["probabilities"][0] if first_ready is None else first_ready
            weight *= np.prod([r["probabilities"][j] for r, j in zip(replies, draw, strict=True)])
            word.append(op)
            count += int(symbol == "R")
        # The carrier is the lower register on each chosen material edge.
        assert source < target and law.load[source] == 1 + charge
        assert law.electric[event(law, (source, target), 0).index] == 0
        bit = int(charge < 0)
        moved = not (hold and segment == len(route) - 1)
        op = event(law, (source, target), bit if moved else 1 - bit)
        input_ray = law.hands[source].copy()
        q = law.readiness_amplitudes(law.store_levels(source))[1][0]
        draw = Branch((0, 0))
        row, replies = law.compare(op, draw)
        assert row["outcome"] == "odd"
        first_ready = replies[0]["probabilities"][0] if first_ready is None else first_ready
        weight *= replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
        if moved:
            assert row["after"]["load"] == [1, 1 + charge]
            assert row["after"]["electric"] == [-charge]
            # The receiving-single instruments address the OTHER carried
            # hand at the old address. None selects the moving signed code.
            assert [r["home"] for r in replies[2:]] == [source, source]
            assert [r["kind"] for r in replies[2:]] == ["work", "phase"]
            np.testing.assert_allclose(
                abs(np.vdot(duet.pulse(row["port"], row["angle"]) @ (q * input_ray), law.hands[target])),
                np.linalg.norm(q * input_ray),
                atol=1e-12,
                rtol=0,
            )
        else:
            assert row["after"] == row["before"] and len(replies) == 2
        word.append(op)
        ticks.append(count + 1)
        receipts.append(row)
        law.check()
    probability = terminal_read(law, receiver)
    return dict(
        receiver_ready=float(probability),
        matched_detector_weight=float(weight),
        source_first_ready=float(first_ready),
        source_ticks_by_holder=ticks,
        offer_weight=setting_probability(law, word),
        transfers=receipts,
        receiver_price2=int(law.reserve2[receiver]),
        signed_load=int(law.load[receiver] - 1),
    )


def levels(graph, charge, route, prefixes, j, receiver_level=4, hold=False):
    return [native(graph, charge, BASIS[:, k], route, prefixes, receiver_level, hold) for k in (0, j)]


def quadratures(graph, charge, route, prefixes, j, receiver_level=4, hold=False):
    sharp = levels(graph, charge, route, prefixes, j, receiver_level, hold)
    weights = [row["matched_detector_weight"] for row in sharp]
    probabilities = [row["receiver_ready"] for row in sharp]
    erased = float(np.dot(weights, probabilities) / sum(weights))
    visibility = 2 * sqrt(weights[0] * weights[1]) / sum(weights)
    rays = [(BASIS[:, 0] + phase * BASIS[:, j]) / sqrt(2) for phase in (1, -1, 1j, -1j)]
    coherent = [native(graph, charge, ray, route, prefixes, receiver_level, hold) for ray in rays]
    p = [row["receiver_ready"] for row in coherent]
    np.testing.assert_allclose(
        [row["matched_detector_weight"] for row in coherent], sum(weights) / 2, atol=1e-12, rtol=0
    )
    np.testing.assert_allclose([(p[0] + p[1]) / 2, (p[2] + p[3]) / 2], erased, atol=1e-12, rtol=0)
    contrast = complex(p[0] - p[1], -(p[2] - p[3])) / visibility
    relative_gap = log(sharp[1]["source_first_ready"] / sharp[0]["source_first_ready"])
    result = dict(
        prefixes=list(prefixes),
        ticks=coherent[0]["source_ticks_by_holder"],
        sharp_readiness=probabilities,
        input_sharp_ready=[s["source_first_ready"] for s in sharp],
        detector_gap=relative_gap,
        erased_ready=erased,
        visibility=visibility,
        ready_quadratures=p,
        normalized=[contrast.real, contrast.imag],
        matched_probability=coherent[0]["matched_detector_weight"] * coherent[0]["offer_weight"],
        scores_per_release=[
            row["receiver_ready"] * row["matched_detector_weight"] * row["offer_weight"]
            for row in coherent
        ],
        transfers=coherent[0]["transfers"],
        receiver_price2=coherent[0]["receiver_price2"],
        signed_load=coherent[0]["signed_load"],
    )
    return result, contrast


def panel(graph, charge, route, j, prefixes):
    tests = []
    reference = None
    for words in prefixes:
        row, z = quadratures(graph, charge, route, words, j)
        if reference is None:
            reference = z
            assert abs(reference) > 1e-4
        ratio = z / reference
        increment = sum(word.count("R") for word in words)
        delta = row["detector_gap"]
        np.testing.assert_allclose(
            ratio,
            np.exp(-1j * delta * increment),
            atol=1e-10,
            rtol=0,
        )
        np.testing.assert_allclose(delta, duet.BETA, atol=1e-12, rtol=0)
        row["phase_change"] = float(np.angle(ratio))
        tests.append(row)
    # First held phase increment and the successive receiver read are
    # determined from measured quadratures, with the sharp readiness gap separate.
    assert abs(tests[1]["phase_change"] + duet.BETA) < 1e-10
    if len(route) == 2:
        np.testing.assert_allclose(
            tests[1]["ready_quadratures"],
            tests[2]["ready_quadratures"],
            atol=1e-12,
            rtol=0,
        )
        # A wait at different carried prices changes the visibility and
        # raw probabilities, although its real amplitude adds no phase.
        assert (
            np.max(abs(np.array(tests[3]["ready_quadratures"]) - tests[4]["ready_quadratures"])) > 1e-6
        )
    return dict(charge=charge, excited_level=j, route=[list(step[:2]) for step in route], tests=tests)


def memory_control(graph, charge):
    moved, z = quadratures(graph, charge, DIRECT, ("R",), 1)
    moved_changed, z2 = quadratures(graph, charge, DIRECT, ("R",), 1, receiver_level=0)
    np.testing.assert_allclose(
        moved["ready_quadratures"], moved_changed["ready_quadratures"], atol=1e-12, rtol=0
    )
    held, h = quadratures(graph, charge, DIRECT, ("R",), 1, hold=True)
    held_changed, h2 = quadratures(graph, charge, DIRECT, ("R",), 1, receiver_level=0, hold=True)
    np.testing.assert_allclose([h, h2], 0, atol=1e-12, rtol=0)
    assert abs(z) > 0.001 and abs(held["erased_ready"] - held_changed["erased_ready"]) > 0.01
    return dict(
        charge=charge,
        opposite_setting_held=held["ready_quadratures"],
        opposite_setting_changed_receiver=held_changed["ready_quadratures"],
        moved_changed_receiver=moved_changed["ready_quadratures"],
    )


def unused_receiver_branches(graph, charge):
    """Verify the marginal over the source's receiving-single detector."""
    law = open_release(graph, charge, (BASIS[:, 0] + BASIS[:, 1]) / sqrt(2), 6, 4)
    op = event(law, (0, 6), int(charge < 0))
    branches, _ = pair_branches(law, op)
    ray = np.kron(law.hands[0], law.hands[6])
    weights = []
    reads = []
    for key, k in branches.items():
        if key[:2] != (0, 0):
            continue
        probability = float(np.linalg.norm(k @ ray) ** 2)
        if probability < 1e-16:
            continue
        trial = deepcopy(law)
        row, replies = trial.compare(op, Branch(key))
        assert row["outcome"] == "odd"
        native_probability = np.prod([r["probabilities"][j] for r, j in zip(replies, key, strict=True)])
        np.testing.assert_allclose(probability, native_probability, atol=1e-12, rtol=0)
        weights.append(probability)
        reads.append(terminal_read(trial, 6))
    np.testing.assert_allclose(reads, reads[0], atol=1e-12, rtol=0)
    expected = native(graph, charge, (BASIS[:, 0] + BASIS[:, 1]) / sqrt(2), DIRECT, ("",))
    np.testing.assert_allclose(
        [sum(weights), reads[0]],
        [expected["matched_detector_weight"], expected["receiver_ready"]],
        atol=1e-12,
        rtol=0,
    )
    return dict(
        charge=charge, native_branches=len(weights), summed_weight=sum(weights), common_ready=reads[0]
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    direct = [("",), ("R",), ("RR",), ("W",), ("RW",), ("WR",)]
    relay = [("", ""), ("R", ""), ("", "R"), ("W", "R"), ("R", "W"), ("", "RR")]
    return dict(
        direct=[panel(graph, sign, DIRECT, j, direct) for sign, j in product((1, -1), (1, 2))],
        relay=[panel(graph, sign, RELAY, 1, relay) for sign in (1, -1)],
        memory=[memory_control(graph, sign) for sign in (1, -1)],
        unused_detector=[unused_receiver_branches(graph, sign) for sign in (1, -1)],
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Transport-clock receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
