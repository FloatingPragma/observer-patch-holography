"""One travelling sign, a matched sender receipt and two competing paid directions."""

import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event, Branch
from ..receipts import same
from . import paid_launch as pl
from .quiet_arms import PAULI, check
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def arrival(sign, vector):
    """A native handoff at 1's and 0's first question. Keep work 3, phase 4."""
    s = pl.opening()
    s.load[[1, 4, 6]] += sign
    s.initial[:] = s.load
    s.reserve2[1] = 8
    s.hands[0] = np.eye(5)[4]
    s.hands[1] = 0
    s.hands[1, 1:3] = vector
    s.energy2 = s.total()
    s.check()
    bit = int(sign == 1)
    op = event(s, (0, 1), bit)
    assert s.mesh.port[op.index] == 1
    receipt, answers = s.compare(op, Branch((0, 0, 2, 4)))
    assert receipt["outcome"] == "odd"
    assert receipt["after"] == {
        "load": [1 + sign, 1],
        "reserve2": [7, 6],
        "electric": [sign],
    }
    check(abs(s.hands[1]) ** 2, np.eye(5)[4])
    ray = s.hands[0, 1:3]
    check(np.linalg.norm(ray), 1)
    chance = float(6.5 / (600 * touch(s, {0, 1})))
    factors = [
        float(a["probabilities"][b]) for a, b in zip(answers, (0, 0, 2, 4), strict=True)
    ]
    assert [a["kind"] for a in answers] == ["readiness", "readiness", "work", "phase"]
    return s, ray, factors, chance * float(np.prod(factors))


def marker(sim):
    # Exclude intervening offers touching 1. Require the next question
    # of 0 and 1 after a side payment to be their common reserve marker.
    matrix, pay, _ = pl.instrument(sim, censor=True)
    v = np.linalg.solve(matrix, pl.inputs())
    check(matrix @ v, pl.inputs())
    g = sim.readiness_amplitudes(sim.store_levels(6))[0]
    cold = pl.product({0: np.diag(g[:3]).ravel()}, np.eye(3).ravel())
    factor = g[4] / float(600 * touch(sim, {0, 1}))
    sides = np.array([pay[3:5].sum(axis=0), pay[1:3].sum(axis=0)])
    return (factor * (sides * cold) @ v).real


def row(table, mark, ray):
    bloch = np.einsum("i,kij,j->k", ray.conj(), PAULI, ray).real
    check(np.linalg.norm(bloch), 1)
    values = pl.arm(table, bloch)["plus"]
    w = mark[:, 0] + mark[:, 1:] @ bloch / 2
    return {**values, "marker": w.tolist(), "six_given_marker": float(w[0] / w.sum())}


def short(sign, vector):
    """First two questions at 0 after receipt. Count other offers as misses."""
    out = []
    for home in (4, 6):
        total = 0.0
        for turn in (0, 1):
            s, _, _, _ = arrival(sign, vector)
            p = 1.0
            for op, expected in [
                (event(s, (0, home), turn), "quiet"),
                (event(s, (0, home), 0, "reserve"), "transferred"),
            ]:
                rec, answers = s.compare(op, Branch((0, 0)))
                assert rec["outcome"] == expected
                p *= answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
            assert s.reserve2[home] == 7 and s.reserve2[0] == 6
            total += 6.5 * p / 82.5**2
        out.append(float(total))
    return out


def pair(sign):
    vectors = [np.array([1, x]) / np.sqrt(2) for x in (1, -1)]
    a, ray, answers, chance = arrival(sign, vectors[0])
    _, other, alt, c = arrival(sign, vectors[1])
    check(answers, alt)
    check(chance, c)
    check(ray.conj() @ other, 0)
    table = pl.responses(a)
    pl.closure(table)
    mark = marker(a)
    plus, minus = [row(table, mark, x) for x in (ray, other)]
    paths = np.array([short(sign, x) for x in vectors])
    g, m = np.exp((np.array([0, 1]) - 3) / 16)
    t = np.exp(-1 / 32)
    tau = 6 * (2 - np.sqrt(3)) / 25
    for index, vec in enumerate(vectors):
        u = law.pulse(1, -sign * pi / 6)[1:3, 1:3] @ vec
        for col, port in enumerate((5, 0)):
            at_ground = abs(law.pulse(port, pi / 6)[0, 1:3] @ u) ** 2
            prediction = (
                13
                / 82.5**2
                * (t * m * g)
                * (t * (m + (g - m) * at_ground))
                * (g + (m - g) * tau)
            )
            check(paths[index, col], prediction)
    return dict(
        sign=sign,
        receipt_probability=chance,
        factors=answers,
        plus=plus,
        minus=minus,
        short=paths.tolist(),
        short_split=float((paths[0] - paths[1]) @ [-1, 1]),
        split=plus["direction"] - minus["direction"],
        matched_split=plus["six_given_marker"] - minus["six_given_marker"],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cases = []
    for sign in (1, -1):
        case = pair(sign)
        assert case["short_split"] > 1.9e-6
        assert case["split"] < -6.9e-9
        assert case["matched_split"] > 5.6e-7
        for arm in ("plus", "minus"):
            result = case[arm]
            assert 0 < sum(result["marker"]) < 1.2e-4
            check(result["refund"], 6.5 * result["1"][0])
        # Erasing the relative phase at home 1 leaves the equal mixture
        # of opposite phases. Marginalize first, then condition on the marker.
        cases.append(case)
    check(cases[0]["receipt_probability"], cases[1]["receipt_probability"])
    # Once the launch has been matched the sender-marker experiment has
    # no branch on which a second axial turn can act before either payment.
    markers = [
        np.mean([c["plus"]["marker"], c["minus"]["marker"]], axis=0) for c in cases
    ]
    check(*markers)
    return dict(cases=cases, erased_marker=markers[0].tolist())


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Incoming phase comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
