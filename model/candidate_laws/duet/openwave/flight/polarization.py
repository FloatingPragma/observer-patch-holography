"""Read the launch polarization from payments after a stable pair disappears."""

from collections import Counter
from itertools import pairwise
from copy import deepcopy
import json
from math import log10, prod, sqrt
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from ..face_signal.rates import settings
from ..frames.survey import opening
from ..radar.power import replies
from ..radar.release import crossed
from .read import turn

OUT = Path(__file__).with_suffix(".json")
SLOTS = Counter(settings())
PANELS = ("0000", "0110", "1001", "1111")
FACES = (0, 7)
D, E = np.eye(5, dtype=complex)[3:]
HANDS = {
    "upper3": D,
    "upper4": E,
    "plus": (D + E) / sqrt(2),
    "left": (D + 1j * E) / sqrt(2),
    "minus": (D - E) / sqrt(2),
    "right": (D - 1j * E) / sqrt(2),
    "oblique": (D + (3 + 4j) * E / 5) / sqrt(2),
    "tilted": (D + 2j * E) / sqrt(5),
}


def prepared(hand, panel, ground=False):
    sim = opening(0, 1)
    sim.hands[0] = hand
    if ground:
        sim.hands[4] = np.eye(5)[0]
    weight = 1.0
    for route in ((0, 1, 2), (13, 18, 8, 3)):
        for a, b in pairwise(route):
            w, p = crossed(sim, a, b)
            assert w == 1
            weight *= p
    for neighbor in panel[:3]:
        other = 1 if neighbor == "0" else 9
        op = event(sim, sorted((2, other)), int(2 < other))
        record, answers = sim.compare(op, Branch([0, 0]))
        assert record["outcome"] == "odd" and sim.load[2] == 2 and sim.load[3] == 0
        weight *= SLOTS[op] / 1200 * prod(r["probabilities"][0] for r in answers)
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert sim.electric @ sim.electric == 5
    return sim, weight


def exposure(sim, face):
    homes = set(sim.face_homes[face])
    return 25 / sum(w for op, w in SLOTS.items() if homes.intersection(sim.actors(op)))


def compare(hand, panel, ground=False):
    sim, weight = prepared(hand, panel, ground)
    op = event(sim, (2, 3), int(panel[-1]))
    payments = np.zeros(2)
    tag = np.zeros(2)
    ready = 0.0
    for seq, record, p, after in replies(sim, op):
        if record["outcome"] != "strict":
            continue
        assert np.all(after.load == 1)
        ready += p
        assert np.flatnonzero(
            abs(after.cycles.T @ after.electric) > 2
        ).tolist() == list(FACES)
        tag += p * (np.array(seq[-2:]) == 4)
        for i, face in enumerate(FACES):
            # Approval is independent of the proposed payee. Read the
            # probability of the all-ready branch with one named payee.
            trial = deepcopy(after)
            q = law.Opportunity("face", face, 0)
            result, answers = trial.compare(q, Branch([0] * 5))
            assert result["outcome"] == "released"
            assert trial.reserve2.sum() - after.reserve2.sum() == 2
            assert max(abs(trial.cycles.T @ trial.electric)) <= 2
            payments[i] += p * prod(x["probabilities"][0] for x in answers)
    assert 0 < ready <= 1
    payment = payments / ready
    prediction = direct(sim, panel, hand)
    np.testing.assert_allclose(prediction, payment, atol=2e-12, rtol=0)
    return dict(
        payment=payment.tolist(),
        tag4=(tag / ready).tolist(),
        log10_weight=log10(weight * ready * SLOTS[op] / 1200),
    )


def direct(sim, panel, hand):
    """Independent upper rotations and the mean ready filter on a received single."""
    x = turn(0, -1) @ turn(1, -1) @ hand
    # 13→18, 18→8, 8→3 use ports 0,1,0 on the incoming vacancy.
    y = turn(0, 1) @ turn(1, 1) @ turn(0, 1) @ E
    for bit in panel[:3]:
        x = turn(int(bit), 1) @ x
    s = 2 * int(panel[-1]) - 1
    x = turn(5, s) @ x
    y = turn(5, -s) @ y
    price = sim.reserve2.copy()
    price[2], price[3] = price[3] + 1, price[2] + 1
    upper = np.exp(law.BETA * (law.GAMMA - price / 2))
    ground = np.exp(-law.BETA * price / 2)
    if abs(sim.hands[4, 0]) > 0.99:
        upper[4] = ground[4]
    for site, z in ((3, x), (2, y)):
        q = abs(z[4]) ** 2
        upper[site] = q * upper[site] + (1 - q) * (upper[site] + ground[site]) / 2
    return [float(prod(upper[h] for h in sim.face_homes[f])) for f in FACES]


def decode(tables):
    """The payment decoder has no access to tag probabilities or port matrices."""
    offset = (tables["upper3"] + tables["upper4"]) / 2
    slopes = np.stack([tables[k] - offset for k in ("upper3", "plus", "left")], axis=-1)
    A = slopes[:3, 0, :]
    gain = slopes[3, 1] @ np.linalg.inv(A)
    cases = {}
    for name in ("minus", "right", "oblique", "tilted", "mixed"):
        observations = tables[name][:3, 0]
        v = np.linalg.solve(A, observations - offset[:3, 0])
        predicted = offset[3, 1] + slopes[3, 1] @ v
        held = tables[name][3, 1]
        assert abs(held - predicted) < 1e-12
        cases[name] = dict(
            input=observations.tolist(),
            inferred=v.tolist(),
            predicted=float(predicted),
            held=float(held),
        )
    return dict(
        cases=cases,
        offset=offset.tolist(),
        response=slopes.tolist(),
        singular=np.linalg.svd(A, compute_uv=False).tolist(),
        amplification=float(np.abs(gain).sum()),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = {name: [compare(h, panel) for panel in PANELS] for name, h in HANDS.items()}
    costs = [q["log10_weight"] for row in raw.values() for q in row]
    # Different holds touch neighbours with different reserves. Match
    # the preparation weights across input rays at each fixed panel.
    assert np.ptp(np.array(costs).reshape(-1, len(PANELS)), axis=0).max() < 2e-12
    tables = {name: np.array([q["payment"] for q in row]) for name, row in raw.items()}
    tables["mixed"] = (tables["upper3"] + tables["upper4"]) / 2
    np.testing.assert_allclose(
        (tables["plus"] + tables["minus"]) / 2, tables["mixed"], atol=1e-12, rtol=0
    )
    result = decode(tables)
    for name, rec in result["cases"].items():
        if name == "mixed":
            expected = [0, 0, 0]
        else:
            a, b = HANDS[name][3:]
            expected = [
                abs(a) ** 2 - abs(b) ** 2,
                2 * (a.conjugate() * b).real,
                2 * (a.conjugate() * b).imag,
            ]
        np.testing.assert_allclose(rec["inferred"], expected, atol=2e-11, rtol=0)
    # Changing polarization scales the two fresh-face chances together.
    ratios = np.array([q[:, 1] / q[:, 0] for q in tables.values()])
    assert np.ptp(ratios) < 1e-12
    sim, _ = prepared(E, PANELS[0])
    chances = [exposure(sim, f) for f in FACES]
    assert chances[0] == chances[1]
    control = compare(HANDS["plus"], PANELS[0], ground=True)
    assert control["log10_weight"] == raw["plus"][0]["log10_weight"]
    p, q = control["payment"]
    np.testing.assert_allclose(
        [p, q],
        tables["plus"][0] * [np.exp(-law.BETA * law.GAMMA), 1],
        rtol=0,
        atol=2e-12,
    )
    return dict(
        panels=list(PANELS),
        trials=len(costs),
        exposure=chances[0],
        face_ratio=float(ratios[0, 0]),
        control=control,
        control_share=q / (p + q),
        raw=raw,
        **result,
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Payment polarization changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
