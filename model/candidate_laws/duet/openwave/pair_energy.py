"""Calibrate the signed pair and the ready response with the phase records hidden."""

from copy import deepcopy
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
BOTH = ("ready", "ready")


def opening(graph, deviations, prices, level=4):
    loads = np.ones(20, int)
    loads[[0, 6]] += deviations
    loads[13] -= sum(deviations)
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[level]
    law.reserve2.fill(6)
    law.reserve2[[0, 6]] = prices
    law.energy2 = law.total()
    law.check()
    return law


def compare(law, kind, u, v, bit, answers):
    index = law.mesh.pair.tolist().index(sorted([u, v]))
    event = duet.Opportunity(kind, index, bit)
    row, reports = law.compare(
        event, recorded_choices=[dict(answer=a) for a in answers]
    )
    choices = {"readiness": ["ready", "wait"], "work": duet.LEVELS, "phase": range(5)}
    probability = 1.0
    for report in reports:
        i = choices[report["kind"]].index(report["answer"])
        probability *= report["probabilities"][i]
    assert probability > 0
    return row, probability


def neutral(graph, level):
    """Keep all four readiness patterns at each price, with either load setting."""
    law = opening(graph, (0, 0), (6, 8), level)
    rates = []
    for step in range(3):
        if step:
            payment, _ = compare(law, "reserve", 0, 6, 1, BOTH)
            assert payment["outcome"] == "transferred"
        joint = np.zeros((2, 2))
        for bit, i, j in product(range(2), repeat=3):
            labels = ("ready", "wait")
            row, prob = compare(
                deepcopy(law), "load", 0, 6, bit, (labels[i], labels[j])
            )
            assert row["before"] == row["after"]
            assert row["before"]["reserve2"] == [6 + step, 8 - step]
            joint[i, j] += prob / 2
        assert abs(joint.sum() - 1) < 1e-12
        rates.append(
            [float(joint[0].sum()), float(joint[:, 0].sum()), float(joint[0, 0])]
        )
    first, middle, last = rates
    assert abs(middle[0] ** 2 - first[0] * last[0]) < 1e-12
    assert abs(first[2] - last[2]) < 1e-12
    slope = log(first[0] / last[0])
    assert abs(slope - log(last[1] / first[1])) < 1e-12
    odds = log(first[0] * (1 - last[0]) / (last[0] * (1 - first[0])))
    assert abs(odds - slope) > 0.1
    return dict(
        level=level, ready_0_6_both=rates, log_ready_ratio=slope, log_odds_ratio=odds
    )


def contact(graph, signs, prices, bit, sender):
    """A positive native detector branch suffices for a deterministic ledger read."""
    law = opening(graph, signs, prices)
    law.hands[0] = np.eye(5)[sender]
    n = sum(s != 0 for s in signs)
    phases = (4, sender)[:n]
    row, _ = compare(law, "load", 0, 6, bit, BOTH + (3,) * n + phases)
    assert row["outcome"] == ("quiet", "odd", "strict")[n]
    assert row["before"]["electric"] == [0]
    after = row["after"]["reserve2"]
    received = []
    if prices == (7, 7):
        # Read the spendable surplus at two separate receivers, retaining empty offers.
        for source, target in [(0, 1), (6, 16)]:
            count = 0
            for _ in range(2):
                payment, _ = compare(law, "reserve", source, target, 0, BOTH)
                assert payment["outcome"] in ("transferred", "empty_reserve")
                count += (
                    payment["after"]["reserve2"][1] - payment["before"]["reserve2"][1]
                )
            received.append(count)
    result = dict(
        after=after, seam=row["after"]["electric"][0], received_halves=received
    )
    if n == 1:
        # With equal prices neither empty payment attempt changes the account.
        back, _ = compare(law, "load", 0, 6, 1 - bit, BOTH + (3, 4))
        assert back["before"] == row["after"] and back["after"] == row["before"]
        result["return_refund"] = (sum(back["after"]["reserve2"]) - sum(after)) / 2
    return result


def ledger(graph, sign, prices, sender):
    bit = int(sign < 0)
    quiet = contact(graph, (0, 0), prices, bit, sender)
    odd = contact(graph, (sign, 0), prices, bit, sender)
    strict = contact(graph, (sign, -sign), prices, bit, sender)
    assert strict == contact(graph, (sign, -sign), prices, 1 - bit, sender)
    assert quiet["after"] == list(prices) and quiet["seam"] == 0
    assert odd["seam"] == strict["seam"] == -sign
    if prices == (7, 7):
        assert [r["received_halves"] for r in (quiet, odd, strict)] == [
            [1, 1],
            [0, 0],
            [2, 2],
        ]
    seam_cost = (sum(prices) - sum(odd["after"])) / 2
    assert seam_cost == odd["return_refund"]
    reserve_gain = (sum(strict["after"]) - sum(prices)) / 2
    endpoint = [(strict["after"][1 - i] - odd["after"][1 - i]) / 2 for i in (0, 1)]
    assert endpoint == [1, 1] and sum(endpoint) == seam_cost + reserve_gain
    assert [a - b for a, b in zip(strict["after"], reversed(prices), strict=True)] == [
        1,
        1,
    ]
    return dict(
        sign_at_0=sign,
        before=list(prices),
        quiet=quiet,
        odd=odd,
        strict=strict,
        seam_cost=seam_cost,
        reserve_gain=reserve_gain,
        release_by_origin_0_6=endpoint,
    )


def alternatives(bill):
    """Predictions of changed load costs with the same carriage and odd transfer bill."""
    odd = bill["odd"]["after"]
    assert bill["sign_at_0"] == 1
    # The vacancy's reserve ends at 0 and the double's at 6.
    unequal = [odd[0] + 1, odd[1] + 3]
    doubled = [q + 4 for q in odd]
    actual = bill["strict"]["after"]
    assert sum(unequal) == sum(actual) and unequal != actual
    assert [unequal[0] + 1, unequal[1] - 1] == actual
    assert sum(doubled) == sum(actual) + 4
    return dict(
        unequal_costs_half_and_three_halves=unequal,
        doubled_costs=doubled,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    readings = [ledger(graph, s, q, 4) for q in [(7, 7), (7, 9)] for s in [1, -1]]
    # Repeat both equal-price sign placements on the free-clock opening.
    assert [ledger(graph, s, (7, 7), 0) for s in [1, -1]] == readings[:2]
    neutral_rates = [neutral(graph, level) for level in [0, 4]]
    bill = readings[0]
    pair = bill["seam_cost"] + bill["reserve_gain"]
    unit = pair / 2
    assert all(row["release_by_origin_0_6"] == [unit, unit] for row in readings)
    # Equal openings. Two separate receivers can spend the same difference.
    strict, odd = bill["strict"]["received_halves"], bill["odd"]["received_halves"]
    assert [(x - y) / 2 for x, y in zip(strict, odd, strict=True)] == [unit, unit]
    slope = neutral_rates[0]["log_ready_ratio"]
    assert abs(neutral_rates[1]["log_ready_ratio"] - slope) < 1e-12
    angle = slope * unit
    assert abs(angle - 1 / 16) < 1e-12
    return dict(
        pair_release=pair,
        release_per_sign=unit,
        inverse_price=round(slope, 12),
        predicted_angle=round(angle, 12),
        rival_strict_reserve2=alternatives(bill),
        equal_price_sender_levels=[4, 0],
        ledger=readings,
        neutral=neutral_rates,
    )


def verify():
    out = collect()
    if not same(out, json.loads(RECEIPT.read_text())):
        raise ValueError("Signed-pair energy calibration changed")
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
