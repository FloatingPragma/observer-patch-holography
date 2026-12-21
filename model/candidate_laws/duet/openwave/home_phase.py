"""Read the clock left at 0 and the clock returning to 0 between the same two contacts."""

from copy import deepcopy
from fractions import Fraction
import json
from math import asin, cos, pi, prod, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import central, current, dual_clock
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ALPHA = pi / 12
TAGS = (0, 3, 4)
ARMS = {"immediate": (), "home_waits": (1, 0), "traveller_waits": (0, 1)}


def proposals(sim, pairs):
    """Each home matches from opening through its own last listed question."""
    pending = set()
    chance = Fraction(1)
    for pair in reversed(pairs):
        pending.update(pair)
        chance *= Fraction(13, 1200) / touch(sim, pending)
    return float(chance)


def question(sim, pair, bit, mask, outcome):
    row, answers = sim.compare(event(sim, pair, bit), Branch(mask))
    assert row["outcome"] == outcome
    prob = prod(
        a["probabilities"][i] for a, i in zip(answers[:2], mask[:2], strict=True)
    )
    return prob, answers


def references(graph, price):
    """Read sharp ground and upper readiness before selecting a successful answer."""
    values = []
    for j in (0, 3):
        sim = central.opening(graph)
        sim.hands[0] = np.eye(5)[j]
        sim.reserve2[0] = int(2 * price)
        sim.energy2 = sim.total()
        _, reports = question(sim, (0, 1), 0, (0, 1), "waiting")
        values.append(reports[0]["probabilities"][0])
    return values


def trip(graph, skip, launch_tag=0):
    sim = central.opening(graph)
    before = sim.reserve2.copy()
    pair = (0, 1)
    weight = 1.0
    for _ in range(2):
        ready, _ = question(sim, pair, 0, (0, 0), "odd")
        weight *= ready
    ready, out = question(sim, pair, 1, (0, 0, 2, launch_tag), "odd")
    assert out[-1]["home"] == 0 and out[-1]["answer"] == launch_tag
    # Departure measures a pure upper hand. Every work outcome acts as a scalar.
    np.testing.assert_allclose(out[-2]["probabilities"], [2 / 15, 2 / 15, 11 / 15])
    mark = out[-1]["probabilities"][launch_tag]
    assert abs(mark - sin(ALPHA) ** 2 / 2) < 1e-12
    weight *= ready * mark
    assert list(sim.reserve2[:2]) == [6, 6] and sim.load[1] == 0
    if skip:
        ready, _ = question(sim, pair, 0, skip, "waiting")
        weight *= ready

    # All three work results contribute. Each sharp refund tag leaves the
    # same ray on 1 for every work result. Keep one representative per tag.
    states = {}
    phase = np.zeros(5)
    refund_ready = None
    for work in range(3):
        for tag in TAGS if work == 0 else (0,):
            branch = deepcopy(sim)
            ready, read = question(branch, pair, 0, (0, 0, work, tag), "odd")
            if refund_ready is None:
                refund_ready = ready
            assert ready == refund_ready
            assert read[-1]["home"] == 1 and read[-1]["answer"] == tag
            if tag == 0:
                phase += read[-2]["probabilities"][work] * np.array(
                    read[-1]["probabilities"]
                )
            if work == 0:
                assert np.array_equal(before, branch.reserve2)
                assert (
                    np.array_equal(branch.load, branch.initial)
                    and not branch.electric.any()
                )
                states[tag] = branch
    assert abs(sum(phase[list(TAGS)]) - 1) < 1e-12
    return states, [pair] * (4 + bool(skip)), weight * refund_ready, phase


def home_clock(phase, skip, p, q, high, link):
    # Tag 4 measures the post-filter upper population without the fringe.
    pop = phase[4] / sin(ALPHA) ** 2
    waits = int(bool(skip) and skip[0] == 1)
    ticks = 1 + int(bool(skip) and skip[0] == 0)
    odds = (q / p) ** ticks * ((1 - q) / (1 - p)) ** waits
    assert abs(odds / (1 + odds) - pop) < 1e-12
    visibility = (2 * sqrt(22) + 2) / 15
    amplitude = 2 * sqrt(pop * (1 - pop)) * visibility * cos(ALPHA)
    delta = link - ALPHA
    contrast = phase[0] - phase[3]
    principal = (asin(-contrast / amplitude) - delta) / high
    assert abs(principal - ticks) < 1e-10
    reflected = (pi - 2 * delta) / high - principal
    period = 2 * pi / high
    for time in (ticks, reflected, principal + period):
        assert abs(contrast + amplitude * sin(delta + high * time)) < 1e-12
    return dict(
        upper_fraction=float(pop),
        fringe_amplitude=amplitude,
        contrast=float(contrast),
        principal=principal,
        reflected=reflected,
        period=period,
        principal_limit=(pi / 2 - delta) / high,
        at_two=-amplitude * sin(delta + 2 * high),
    )


def suffix(sim, pairs, port, bit):
    """Return every phase rate at 1 jointly with the suffix through its work tag 1."""
    chain = list(pairs)
    prob = 1.0
    for pair, choice, key, outcome in (
        ((0, 1), 0, (0, 1), "waiting"),
        ((0, current.PEER[port]), 0, (0, 0), "odd"),
        ((0, 1), 0, (0, 0), "odd"),
        ((1, 2), 1, (0, 0), "odd"),
        ((0, 1), bit, (0, 0, 1, 1), "strict"),
    ):
        ready, read = question(sim, pair, choice, key, outcome)
        prob *= ready
        chain.append(pair)
    assert read[3]["home"] == read[-1]["home"] == 1 and read[3]["answer"] == 1
    rates = prob * read[3]["probabilities"][1] * np.array(read[-1]["probabilities"])
    return rates, proposals(sim, chain)


def spectator_factor(tag, port, p, q):
    # Before exiting at 2, spectator 1 waits once then answers ready
    # twice, or three times for port 1. All its holds commute with score.
    n = 2 + int(port == 1)
    if tag == 4:
        return 1.0
    return (1 + (1 - p) * p**n / ((1 - q) * q**n)) / 2


def carrier(states, pairs, weight, phase, ref, calibration, base, ticks):
    low, high, link = (calibration[x] for x in ("low", "high", "link"))
    matrix = np.array(calibration["calibration_matrix"])
    groups = []
    for tag in TAGS:
        rates, factors, ratios = [], [], []
        for port, bit, _ in dual_clock.READERS:
            row, factor = suffix(deepcopy(states[tag]), pairs, port, bit)
            factors.append(factor)
            ratios.append(spectator_factor(tag, port, *ref))
            rates.extend(weight * phase[tag] * row)
        # Work only with joint probabilities. Undo known detector changes
        # without normalizing separately on the four successful suffixes.
        raw = np.array(rates)
        ratio = np.repeat(ratios, 5)
        adjusted = raw / ratio
        z = np.linalg.solve(matrix[dual_clock.KEEP], adjusted[dual_clock.KEEP])
        assert min(z[:3]) > 0
        mass = weight * phase[tag]
        assert abs(z[:3].sum() / mass - 1) < 1e-10
        contrast = (z[3::2] + 1j * z[4::2])[:2]
        assert min(abs(contrast)) / mass > 0.29
        vis = contrast / [2 * sqrt(z[0] * z[i]) for i in (1, 2)]
        np.testing.assert_allclose(abs(vis), 1, atol=1e-10, rtol=0)
        relative = vis / base * np.exp(-1j * np.array([0, link]))
        np.testing.assert_allclose(
            relative, np.exp(-1j * np.array([low, high]) * ticks), atol=1e-10, rtol=0
        )
        predicted = dual_clock.predict(
            matrix, z[:3], base, 1, low, high, link, extra=ticks - 4
        )
        alternative = dual_clock.predict(
            matrix, z[:3], base, 1, low, high, link, extra=5 - ticks
        )
        predicted *= ratio
        alternative *= ratio
        np.testing.assert_allclose(predicted, raw, rtol=1e-9, atol=0)
        held = dual_clock.HELD
        assert np.max(abs(1 - alternative[held] / raw[held])) > 0.05
        groups.append(
            dict(
                refund_tag=tag,
                recovered_angles=np.angle(relative).tolist(),
                min_normalized_contrast=float(min(abs(contrast)) / mass),
                proposal_factors=factors,
                spectator_factors=ratios,
                joint_given_proposals=raw.tolist(),
                held_per_opening=(raw * np.repeat(factors, 5))[held].tolist(),
                predicted_held=(predicted * np.repeat(factors, 5))[held].tolist(),
                other_duration_held=(alternative * np.repeat(factors, 5))[
                    held
                ].tolist(),
            )
        )
    return groups


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    calibration = dual_clock.verify()
    matrix = np.array(calibration["calibration_matrix"])
    base, _, _ = dual_clock.read(graph, matrix, False, 0)
    home, peer = references(graph, 3), references(graph, 3.5)
    arms = {}
    for name, skip in ARMS.items():
        states, pairs, weight, phase = trip(graph, skip)
        _, _, reversed_weight, reversed_phase = trip(graph, skip, launch_tag=3)
        assert abs(weight / reversed_weight - 1) < 1e-12
        np.testing.assert_allclose(
            reversed_phase, phase[[3, 1, 2, 0, 4]], atol=1e-12, rtol=0
        )
        chance = proposals(states[0], pairs)
        ticks = 4 + int(bool(skip) and skip[1] == 0)
        arms[name] = dict(
            match_given_proposals=weight,
            match_per_opening=chance * weight,
            refund_tags=phase[list(TAGS)].tolist(),
            reversed_launch_tags=reversed_phase[list(TAGS)].tolist(),
            home=home_clock(
                phase, skip, *home, calibration["high"], calibration["link"]
            ),
            material_whole=ticks,
            material_trip=ticks - 3,
            material_by_tag=carrier(
                states, pairs, weight, phase, peer, calibration, base, ticks
            ),
        )

    observed = arms["home_waits"]["home"]
    delta = calibration["link"] - ALPHA
    high = calibration["high"]
    assert 0 < delta + 2 * high < delta + 16 * high < pi
    floor = min(sin(delta + x * high) for x in (2, 16))
    assert abs(-floor * observed["fringe_amplitude"] - observed["at_two"]) < 1e-12
    assert (
        min(sin(delta + x * high) for x in (1.984, 16)) * observed["fringe_amplitude"]
        > 0.169
    )
    mean = -observed["contrast"] / observed["fringe_amplitude"]
    tail = (floor - mean) / (1 + floor)
    assert tail > 0.11
    return dict(
        ground_upper_at_three=home,
        ground_upper_at_three_and_half=peer,
        tag_order=list(TAGS),
        held_indices=dual_clock.HELD,
        tail_needed_above_sixteen=tail,
        arms=arms,
    )


def verify():
    result = collect()
    stored = json.loads(RECEIPT.read_text())
    if not same(result, stored):
        raise ValueError("Two clocks on a matched departure and return changed")
    for name, data in result["arms"].items():
        other = stored["arms"][name]
        for row, old in zip(
            data["material_by_tag"], other["material_by_tag"], strict=True
        ):
            for field in (
                "proposal_factors",
                "joint_given_proposals",
                "held_per_opening",
                "predicted_held",
                "other_duration_held",
            ):
                np.testing.assert_allclose(row[field], old[field], rtol=1e-9, atol=0)
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
