"""Strict phase, fixed addresses and paid receipts with one local detector hidden."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import paid_decay, strict
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=1e-12, atol=2e-15)


def trial(graph, sign, x, z, face):
    sim, op = strict.prepare(graph, (0, 2), 0, 0)
    sim.hands[1, 3:] *= sign
    h = 2 if face == 0 else 5
    assert {0, 1, h} <= set(sim.face_homes[face])
    weight = 600 * touch(sim, {0, 1, h})
    assert weight == 167.5 and 600 * touch(sim, {1, h}) == 125
    steps = [
        (op, (0, 0, 0, 1, x, z), "strict"),
        (law.Opportunity("face", face, 0), (0,) * 5, "stable"),
        (event(sim, (1, h), 0, "reserve"), (0, 0), "transferred"),
    ]
    probabilities = []
    for offer, choices, outcome in steps:
        rec, replies = sim.compare(offer, Branch(choices))
        assert rec["outcome"] == outcome
        probabilities.append(
            np.prod(
                [a["probabilities"][i] for a, i in zip(replies, choices, strict=True)]
            )
        )
    assert sim.reserve2[0] == 7 and sim.reserve2[1] == 6 and sim.reserve2[h] == 7
    return np.array(probabilities)


def arm(graph, sign, x, face, rates):
    g, d, r = np.exp(np.array([-3, law.GAMMA - 3, -0.5]) / 16)
    v = 2 * np.sqrt(22) / 13
    polarity = sign if x == 0 else -sign
    lower_tag = (1 + polarity * v) / 2
    t = lower_tag / 2
    post = g * t / (g * t + d * (1 - t))
    rows = np.array([trial(graph, sign, x, z, face) for z in (0, 3, 4)])
    strict_p, face_p, pay_p = rows.T
    check(strict_p / strict_p.sum(), [t, t, 1 - lower_tag])
    a = r * (g + d) / 2
    check(face_p, a * d**3 * np.array([a, a, r * d]))
    check(
        pay_p,
        r * d * np.array([(g * g + d * d) / (g + d), (g * g + d * d) / (g + d), d]),
    )
    p = (6.5 * 2.5 / 167.5**2) * strict_p * face_p
    payment = float(p @ pay_p / p.sum())
    check(payment, r * d * (g * post + d * (1 - post)))
    late = {
        clock: float(post * rates["DT"][clock] + (1 - post) * rates["DD"][clock])
        for clock in ("questions", "ticks")
    }
    return dict(
        phase=x,
        tag_mass=p.tolist(),
        matched=float(p.sum()),
        lower_weight=float(post),
        payment=payment,
        per_opening=float(p @ pay_p / 125),
        fixed_tag=pay_p.tolist(),
        late=late,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    rates = paid_decay.stationary(graph, 2)
    rows = {}
    tables = []
    for sign, name in ((1, "plus"), (-1, "minus")):
        sim, op = strict.prepare(graph, (0, 2), 0, 0)
        sim.hands[1, 3:] *= sign
        branches, _ = pair_branches(sim, op)
        tables.append(strict.distribution(branches, [np.kron(*sim.hands[:2])]))
        rows[name] = [arm(graph, sign, x, 0, rates) for x in (0, 3)]
        for item in rows[name]:
            held = arm(graph, sign, item["phase"], 5, rates)
            assert same(item, held)
    # Verify the permutation for every work pair and both phase outputs.
    check(tables[0], tables[1][:, :, [3, 1, 2, 0, 4], :])
    for x in (0, 3):
        for block in (np.eye(5) - law.DOUBLET, law.DOUBLET):
            a, b = [block @ law.basis(0)[:, k] for k in (x, 3 - x)]
            check(np.outer(a, a.conj()), np.outer(b, b.conj()))
    for key in ("tag_mass", "matched", "per_opening"):
        check(*[np.sum([a[key] for a in items], axis=0) for items in rows.values()])
    plus, minus = rows["plus"][0], rows["minus"][0]
    v = 2 * np.sqrt(22) / 13
    ratio = (1 + v) / (1 - v)
    check(np.array(plus["tag_mass"]) / minus["tag_mass"], [ratio, ratio, 1 / ratio])
    for name, index in product(rows, range(2)):
        check(rows[name][index]["fixed_tag"], plus["fixed_tag"])
    assert plus["payment"] < 0.87 < 0.91 < minus["payment"]
    assert minus["late"]["ticks"] - plus["late"]["ticks"] > 4.16e-5
    return dict(
        rows=rows, tag_ratio=float(ratio), strict_probability=float(tables[0].sum())
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Strict payment comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
