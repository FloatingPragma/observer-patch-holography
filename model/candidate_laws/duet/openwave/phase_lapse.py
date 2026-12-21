"""Two responses to the same series of stable face questions."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import acos, comb, prod, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import cycle
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def isolate(sim):
    for kind, count, choices in (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)):
        for j, k in product(range(count), range(choices)):
            op = law.Opportunity(kind, j, k)
            if {0, 6}.isdisjoint(sim.actors(op)):
                row = deepcopy(sim).apply(op)
                assert row["before"] == row["after"]


def launch(graph, sign, price2):
    sim = cycle.opening(graph, sign)
    sim.reserve2[[0, 6]] = price2 + 1
    sim.energy2 = sim.total()
    isolate(sim)
    op = event(sim, (0, 6), int(sign < 0))
    weight = 0.0
    for work in range(3):
        trial = deepcopy(sim)
        key = (0, 0, work, 4)
        row, replies = trial.compare(op, Branch(key))
        assert row["outcome"] == "odd" and row["after"]["reserve2"] == [price2] * 2
        assert replies[-1]["home"] == 0 and abs(trial.hands[0, 4]) > 1 - 1e-13
        weight += prod(r["probabilities"][i] for r, i in zip(replies, key, strict=True))
    assert trial.load[6] == 1 + sign
    isolate(trial)
    return trial, op, weight * 13 / 250


def faces(sim):
    """Sum all 32 answers for one stable face in both orientations of the sign."""
    union = touch(sim, {0, 6})
    selected = [j for j, homes in enumerate(sim.face_homes) if {0, 6}.issubset(homes)]
    assert Fraction(str(law.OFFER_WEIGHTS[1])) * len(selected) / 12 / union == Fraction(1, 5)
    assert Fraction(str(law.OFFER_WEIGHTS[0])) / 60 / union == Fraction(13, 250)
    previous = None
    for j in selected:
        for k in range(5):
            op = law.Opportunity("face", j, k)
            assert deepcopy(sim).apply(op)["outcome"] == "stable"
        actors = list(sim.actors(op))
        joint = np.zeros((2, 2))
        for answer in product((0, 1), repeat=5):
            row, replies = deepcopy(sim).compare(op, Branch(answer))
            assert row["before"] == row["after"]
            assert row["outcome"] == ("waiting" if any(answer) else "stable")
            value = prod(r["probabilities"][i] for r, i in zip(replies, answer, strict=True))
            joint[answer[actors.index(0)], answer[actors.index(6)]] += value
        assert abs(joint.sum() - 1) < 1e-13
        np.testing.assert_allclose(joint, np.outer(joint.sum(1), joint.sum(0)), atol=1e-13, rtol=0)
        if previous is not None:
            np.testing.assert_allclose(joint, previous, atol=1e-13, rtol=0)
        previous = joint
    return op, float(joint[0].sum())


def pair_of_moves(sim, face, transfer, n, k):
    """One term of the binomial sum, marginalizing all other homes' face replies."""
    sim = deepcopy(sim)
    index = list(sim.actors(face)).index(6)
    weight = 1.0
    for j in range(n):
        key = [0] * 5
        key[index] = int(j >= k)
        row, read = sim.compare(face, Branch(key))
        assert row["before"] == row["after"]
        weight *= read[index]["probabilities"][key[index]]
    for move in (0, 1):
        op = event(sim, (0, 6), transfer.choice ^ move)
        row, read = sim.compare(op, Branch((0, 0)))
        assert row["outcome"] == "odd"
        assert (row["before"] != row["after"]) == bool(move)
        weight *= read[0]["probabilities"][0] * read[1]["probabilities"][0]
    assert sim.load[6] == 1 and not np.any(sim.electric)
    return weight


def from_returns(rates):
    # First differences cancel the unknown constant response.
    diff = np.diff(rates)
    h = np.column_stack([diff[:2], diff[1:3]])
    a, b = np.linalg.solve(h, diff[2:4])
    angle = acos(b / (2 * sqrt(-a)))
    predicted = list(diff[:4])
    for i in (2, 3):
        predicted.append(a * predicted[i] + b * predicted[i + 1])
    np.testing.assert_allclose(predicted, diff, atol=1e-13, rtol=0)
    return angle


def panel(graph, sign, price2):
    sim, op, launch_mass = launch(graph, sign, price2)
    face, d = faces(sim)
    p, q = [cycle.binary(sim, ray) for ray in cycle.BASIS[:2]]
    a = (q - cycle.binary(sim, sim.hands[6])) / (q - p)
    z = sqrt((1 - p) * (1 - q)) + sqrt(p * q) * np.exp(-1j / 16)
    base = q * (a * p + (1 - a) * q) + (p - q) * (a * a * p + (1 - a) ** 2 * q)
    cross = 2 * (p - q) * a * (1 - a) * sqrt(p * q) * np.exp(-1j / 16)
    readings = []
    for n in range(7):
        value = sum(comb(n, k) * pair_of_moves(sim, face, op, n, k) for k in range(n + 1))
        assert abs(value - d**2 * (base + (cross * z**n).real)) < 1e-13
        joint = launch_mass * (0.2**n) * (13 / 250) ** 2 * value
        readings.append(dict(n=n, given_settings=value, joint=joint))
    angle = from_returns([r["given_settings"] for r in readings])
    assert abs(angle - abs(np.angle(z))) < 2e-8
    return dict(
        sign=sign,
        price=price2 / 2,
        face_ready_0=d,
        per_question_from_motion=round(angle, 6),
        per_question_formula=float(abs(np.angle(z))),
        visibility_per_question=float(abs(z)),
        readings=readings,
    )


def bound():
    iv = MPIntervalContext()
    iv.dps = 35
    delta = iv.mpf(1) / 16

    def frequency(price):
        p, q = iv.exp(-price * delta), iv.exp((1 - price) * delta)
        r = iv.sqrt(p * q)
        return iv.atan2(r * iv.sin(delta), iv.sqrt((1 - p) * (1 - q)) + r * iv.cos(delta))

    difference = iv.exp(-delta / 2) - frequency(3.5) / frequency(3)
    assert iv.mpf("0.00051084") < difference < iv.mpf("0.00051085")


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert law.BETA == 1 / 16
    bound()
    graph = law.graph()
    panels = [panel(graph, sign, price2) for sign in (1, -1) for price2 in (6, 7)]
    a, b = panels[:2]
    ready = b["face_ready_0"] / a["face_ready_0"]
    phase = b["per_question_formula"] / a["per_question_formula"]
    assert 0.00051084 < ready - phase < 0.00051085
    for left, right in zip(panels[:2], panels[2:], strict=True):
        assert same(left["readings"], right["readings"])
    return dict(ready_ratio=ready, phase_ratio=phase, panels=panels)


def verify():
    data = collect()
    recorded = json.loads(RECEIPT.read_text())
    if not same(data, recorded):
        raise ValueError("Shared face comparison changed")
    for run, old in zip(data["panels"], recorded["panels"], strict=True):
        for row, ref in zip(run["readings"], old["readings"], strict=True):
            if abs(row["joint"] / ref["joint"] - 1) > 1e-11:
                raise ValueError("Joint face probability changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
