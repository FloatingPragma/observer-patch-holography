"""A matched transfer with every local count fixed at each price."""

from collections import Counter
from fractions import Fraction
import json
from math import prod, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import central, current, dual_clock
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def matched(graph, late, port, bit, equal):
    sim = central.opening(graph)
    counts = Counter()
    offers = []
    weight = 1.0
    sign_ticks = 0
    trip_ticks = 0
    trip_home = []
    itinerary = []

    def ask(a, b, choice, key, outcome, kind="load"):
        nonlocal weight
        op = event(sim, (a, b), choice, kind)
        offers.append(op)
        row, reports = sim.compare(op, Branch(key))
        assert row["outcome"] == outcome
        weight *= prod(report["probabilities"][k] for report, k in zip(reports[:2], key[:2], strict=True))
        return row, reports

    before = int(late)
    after = 1 - before
    # The two inserted questions have the same address and setting.
    # At 0 both are waits. At 1 either the early or the late answer is ready.
    loan = (
        (0, 4, 1, (0, 0), "transferred", "reserve"),
        (0, 1, 0, (0, 0), "odd", "load"),
        (0, 1, 0, (1, before), "waiting", "load"),
        (0, 1, 1, (0, 0), "odd", "load"),
        (0, 1, 0, (1, after), "waiting", "load"),
        (0, 1, 1, (0, 0), "odd", "load"),
        (0, 1, 0, (0, 0), "odd", "load"),
        (0, 4, 0, (0, 0), "transferred", "reserve"),
    )
    # In the second preparation 1 lends its own half to 0 and gets
    # it back before launch. The two travelling clocks now see equal
    # reserves throughout the interval from departure to reunion.
    equal_price = (
        loan[1],
        (0, 1, 1, (0, 0), "transferred", "reserve"),
        loan[2],
        (0, 1, 0, (0, 0), "transferred", "reserve"),
        *loan[3:7],
    )
    steps = equal_price if equal else loan
    depart = 4 if equal else 3
    original = sim.reserve2.copy()
    for idx, (a, b, choice, key, outcome, kind) in enumerate(steps):
        holder = int(np.flatnonzero(sim.load == 0)[0])
        assert holder in (a, b)
        for home, answer in zip((a, b), key, strict=True):
            price = int(sim.reserve2[home])
            counts[home, price, answer] += 1
            if home == 1 and (idx == 2 or depart < idx <= depart + 3):
                assert price == (6 if equal else 7)
            if home == holder:
                sign_ticks += 1 - answer
                if depart < idx <= depart + 3:
                    assert holder == 1
                    trip_ticks += 1 - answer
            if home == 0 and depart < idx <= depart + 3:
                trip_home.append([price, answer])
        row, replies = ask(a, b, choice, key, outcome, kind)
        itinerary.append([a, b, kind, choice, row["before"], row["after"]])
        if len(replies) > 2:
            assert idx in (depart, depart + 3)
            assert abs(replies[-1]["probabilities"][4] - 1) < 1e-12
            assert replies[-1]["answer"] == 4
    assert np.array_equal(sim.reserve2, original)
    assert np.array_equal(sim.load, sim.initial) and not sim.electric.any()
    assert abs(sim.hands[1, 4]) > 1 - 1e-12
    assert sign_ticks == 6 + int(late) and trip_ticks == 2 + int(late)
    assert trip_home == [[6, 1], [6, 0], [6, 0]]
    prefix = weight
    ask(0, 1, 0, (0, 1), "waiting")
    ask(0, current.PEER[port], 0, (0, 0), "odd")
    ask(0, 1, 0, (0, 0), "odd")
    ask(1, 2, 1, (0, 0), "odd")
    # The conditional phase table at 1 must be read on the work-1
    # branch even when some other label is more likely.
    _, read = ask(0, 1, bit, (0, 0, 1, 1), "strict")
    assert read[3]["home"] == read[-1]["home"] == 1
    assert read[3]["answer"] == 1
    raw = weight * read[3]["probabilities"][1] * np.array(read[-1]["probabilities"])
    mass = Fraction(1)
    active = set()
    for op in reversed(offers):
        active.update(sim.actors(op))
        mass *= (Fraction(13, 1200) if op.kind == "load" else Fraction(1, 600)) / touch(sim, active)
    return counts, itinerary, sign_ticks, trip_ticks, prefix, raw, float(mass)


def analyze(graph, late, matrix, start, low, high, link, equal):
    cases = [matched(graph, late, port, b, equal) for port, b, _ in dual_clock.READERS]
    counts, itinerary, ticks, transit, prefix, _, _ = cases[0]
    assert all(item[:5] == cases[0][:5] for item in cases)
    raw = np.concatenate([item[-2] for item in cases])
    factors = np.repeat([item[-1] for item in cases], 5)
    keep = dual_clock.KEEP
    z = np.linalg.solve(matrix[keep], raw[keep])
    assert abs(z[:3].sum() - prefix) < 2e-12
    assert min(z[:3]) > 0
    contrast = (z[3::2] + 1j * z[4::2])[:2]
    assert min(abs(contrast)) > 1e-5
    measured = contrast / np.array([2 * sqrt(z[0] * z[i]) for i in (1, 2)])
    np.testing.assert_allclose(abs(measured), 1, atol=1e-10, rtol=0)
    corrected = measured / start * np.exp(-1j * np.array([0, link]))
    gaps = np.array([low, high])
    np.testing.assert_allclose(corrected, np.exp(-1j * gaps * ticks), atol=1e-10, rtol=0)
    predicted = dual_clock.predict(matrix, z[:3], start, 1, low, high, link, extra=ticks - 4)
    other = dual_clock.predict(matrix, z[:3], start, 1, low, high, link, extra=9 - ticks)
    np.testing.assert_allclose(predicted / raw, 1, atol=2e-9, rtol=0)
    assert max(abs(other[dual_clock.HELD] - raw[dual_clock.HELD])) > 1e-9
    select = []
    for i in dual_clock.HELD:
        group = slice((i // 5) * 5, (i // 5 + 1) * 5)
        select.append(dict(
            index=i,
            observed=float(raw[i] / sum(raw[group])),
            same_population_other_time=float(other[i] / sum(other[group])),
            per_opening=float(raw[i] * factors[i]),
        ))
    return dict(
        extra_tick="after" if late else "before",
        prefix_answers=prefix,
        material_ticks=ticks,
        trip_ticks=transit,
        angles=np.angle(corrected).tolist(),
        matched_rates=raw.tolist(),
        setting_factors=factors[::5].tolist(),
        withheld=select,
    ), counts, itinerary


def panel(graph, calibration, matrix, start, equal):
    records = [
        analyze(graph, late, matrix, start, calibration["low"], calibration["high"], calibration["link"], equal)
        for late in (False, True)
    ]
    assert records[0][1:] == records[1][1:]
    first, second = [rec[0] for rec in records]
    assert first["setting_factors"] == second["setting_factors"]
    assert first["prefix_answers"] != second["prefix_answers"]
    return dict(
        lender=1 if equal else 4,
        counts=[dict(home=i, price2=q, wait=w, number=n) for (i, q, w), n in sorted(records[0][1].items())],
        itinerary=records[0][2],
        arms=[first, second],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    calibration = dual_clock.verify()
    matrix = np.array(calibration["calibration_matrix"])
    start, _, _ = dual_clock.read(graph, matrix, False, 0)
    panels = [panel(graph, calibration, matrix, start, equal) for equal in (True, False)]
    for a, b in zip(panels[0]["arms"], panels[1]["arms"], strict=True):
        np.testing.assert_allclose(a["angles"], b["angles"], atol=1e-10, rtol=0)
    return dict(panels=panels)


def verify():
    result = collect()
    stored = json.loads(RECEIPT.read_text())
    if not same(result, stored):
        raise ValueError("Shifted answer on a travelling vacancy changed")
    for new, ref in zip(result["panels"], stored["panels"], strict=True):
        for arm, old in zip(new["arms"], ref["arms"], strict=True):
            for field in ("setting_factors", "matched_rates"):
                np.testing.assert_allclose(arm[field], old[field], atol=0, rtol=1e-10)
            a = [r["per_opening"] for r in arm["withheld"]]
            b = [r["per_opening"] for r in old["withheld"]]
            np.testing.assert_allclose(a, b, atol=0, rtol=1e-10)
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
