"""Which changes of relative sign survive an apparently neutral return?"""

from collections import defaultdict
from copy import deepcopy
from itertools import pairwise, product
import json
from math import log10
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, WORK, event, pair_branches
from ...receipts import same
from . import survey

OUT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)
ROUTES = {
    "local": ([0], {}),
    "rest": ([0], dict(rest=10)),
    "forward": (survey.FACE, dict(compensate=True)),
    "reverse": (survey.FACE[::-1], dict(compensate=True)),
    "wait": (survey.FACE, dict(compensate=True, skip=0)),
}


def predict(sign, hand, route, row=None, uniform=False):
    """No fitted phase or measured prices. One common scalar drops per question."""
    energies = np.array([a + b * law.GAMMA for a, b in law.HAND_ENERGIES])
    if uniform:
        energies[:3] = energies[:3].mean()
    ready = np.diag(np.exp(law.BETA * (0.5 - 1j) * energies))
    mesh = survey.GRAPH[0]

    def hold(a, b):
        link = mesh.pair.tolist().index(sorted((a, b)))
        return law.pulse(int(mesh.port[link]), sign * np.pi / 6)

    path, settings = ROUTES[route]
    z = np.linalg.matrix_power(ready, settings.get("rest", 0)) @ hand
    # Every edge is blank before use. The two native turns are inverse.
    for j, (a, b) in enumerate(pairwise(path)):
        u = hold(a, b)
        first = np.eye(5) if j == settings.get("skip") else u
        z = u.conj().T @ ready @ first @ ready @ z
    if row is not None:
        z = np.linalg.matrix_power(hold(0, row) @ ready, 3) @ z
    # The cancelling partner is entirely upper, so the strict minus is
    # relative to the lower block. The last rotation is the moving one.
    z = hold(0, 6).conj().T @ (np.eye(5) - 2 * law.DOUBLET) @ ready @ z
    z /= np.linalg.norm(z)
    return sum(abs(law.basis(6).conj().T @ w @ z) ** 2 for w in WORK)


def trial(sign, hand, route, row):
    path, settings = ROUTES[route]
    sim = survey.opening(0, sign)
    sim.hands[0] = hand
    op, word, ticks, bills = survey.traverse(
        sim, survey.asks(path, sign, None, row, **settings)
    )
    assert op == event(sim, (0, 6), int(sign < 0)) and sim.electric[op.index] == 0

    # Include both terminal work meters and the unobserved phase at 0.
    branches, record = pair_branches(sim, op)
    pair = np.kron(sim.hands[0], sim.hands[6])
    p = np.zeros(5)
    for key, action in branches.items():
        if key[:2] == (0, 0):
            p[key[-1]] += np.linalg.norm(action @ pair) ** 2
    assert record["outcome"] == "strict" and 0 < p.sum() <= 1
    word += log10(law.OFFER_WEIGHTS[0] / 60 * p.sum())
    p /= p.sum()
    np.testing.assert_allclose(p, predict(sign, hand, route, row), rtol=0, atol=1e-11)

    # Independent sequential replay. Home 6 sent a pure upper hand, so
    # conditioning on 0's work and phase after exchange leaves 6 unchanged.
    replay = np.zeros(5)
    for work in range(3):
        copy = deepcopy(sim)
        receipt, answers = copy.compare(op, Branch([0, 0, 2, work]))
        assert all(receipt[k] == v for k, v in record.items())
        assert answers[-1]["home"] == 6
        replay += answers[3]["probabilities"][work] * np.array(answers[-1]["probabilities"])
        assert np.all(copy.load == 1)
        releases = survey.settle(copy)
    np.testing.assert_allclose(replay, p, rtol=0, atol=1e-12)
    ticks[0] += 1
    ticks[6] += 1
    return dict(
        tag=p.tolist(), log10_weight=word, ticks=ticks, bills=bills, releases=releases
    )


def compare(sign, a, b, phase, row):
    hands = [(E[a] + k * phase * E[b]) / np.sqrt(2) for k in (1, -1)]
    intensity = [abs(law.basis(0).conj().T @ h) ** 2 for h in hands]
    np.testing.assert_allclose(intensity[0], intensity[1], atol=1e-12)
    result = {}
    for route in ROUTES:
        plus, minus = [trial(sign, h, route, row) for h in hands]
        for key in ("ticks", "bills", "releases"):
            assert plus[key] == minus[key]
        assert abs(plus["log10_weight"] - minus["log10_weight"]) < 1e-11
        change = np.array(plus["tag"]) - minus["tag"]
        result[route] = dict(
            plus=plus["tag"],
            minus=minus["tag"],
            contrast=float(change[4] if a == 3 else change[0] - change[3]),
            **{k: v for k, v in plus.items() if k != "tag"},
        )
    for other in ("reverse", "wait"):
        assert result[other]["bills"] == result["forward"]["bills"]
    assert result["reverse"]["ticks"] == result["forward"]["ticks"]
    if a == 3:
        for route in ("forward", "reverse", "rest"):
            for key in ("plus", "minus"):
                np.testing.assert_allclose(
                    result[route][key], result["local"][key], atol=1e-11, rtol=0
                )
    else:
        for h in hands:
            np.testing.assert_allclose(
                predict(sign, h, "forward", uniform=True),
                predict(sign, h, "reverse", uniform=True),
                atol=1e-11,
                rtol=0,
            )
    return dict(initial=intensity[0].tolist(), routes=result)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    return {
        str(s): dict(
            upper={str(j): compare(s, 3, 4, 1, j) for j in survey.CONTACTS[0]},
            mixed={str(a): compare(s, a, 3, 1j if a == 0 else 1, None) for a in range(3)},
        )
        for s in (-1, 1)
    }


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Relative-sign readings changed")
    return result


def width_check():
    """Compare all one-contact effects on the full carrier and spectator space."""
    mesh = survey.GRAPH[0]
    links = [int(np.flatnonzero(mesh.port == j)[0]) for j in np.unique(mesh.port)]
    assert len(links) == 3
    effects = 0
    witness = []

    def defect(effect, side):
        e = effect.reshape(5, 5, 5, 5)
        if side:
            e = e.transpose(1, 0, 3, 2)
        # The partner's input is unrestricted. No T-D block and an identity
        # on D make the carrier's cross phase and D orientation invisible.
        return max(
            np.max(abs(e[:3, :, 3:, :])),
            np.max(abs(e[3, :, 4, :])),
            np.max(abs(e[3, :, 3, :] - e[4, :, 4, :])),
        )

    cases = product(links, range(2), (-1, 1), range(2), (False, True))
    for link, side, sign, bit, strict in cases:
        i, j = map(int, mesh.pair[link][:: 1 if side == 0 else -1])
        load = np.ones(mesh.n, int)
        load[i] += sign
        if strict:
            load[j] -= sign
        sim = law.ExponentialRepair(load, *survey.GRAPH)
        sim.reserve2.fill(17)
        sim.energy2 = sim.total()
        branches, receipt = pair_branches(sim, law.Opportunity("load", link, bit))
        assert receipt["outcome"] == ("strict" if strict else "odd")
        grouped = defaultdict(lambda: np.zeros((25, 25), complex))
        resolved = []
        for key, matrix in branches.items():
            effect = matrix.conj().T @ matrix
            grouped[key[:4] if strict else key] += effect
            if strict:
                resolved.append(defect(effect, side))
        if strict:
            witness.append(max(resolved))
        for effect in grouped.values():
            assert defect(effect, side) < 1e-12
            effects += 1
    return effects, float(min(witness))


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
