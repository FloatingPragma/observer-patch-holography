"""Recover a link angle on repeated excursions without selecting successful returns."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
from math import acos, atan2, ceil, cos, exp, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, WORK, event, pair_branches
from ..receipts import same
from . import current
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ARMS = (1, 4, 6)
THETA = 5 / 18
P0 = exp(-3 * d.BETA)
PD = exp((d.GAMMA - 3) * d.BETA)
WEIGHT = F(13, 165)
HIT = float(WEIGHT) * PD * (P0 + PD) / 2


def opening(graph, s):
    loads = np.ones(20, int)
    loads[0], loads[13] = 1 + s, 1 - s
    sim = d.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[:2] = 7
    sim.hands[[0, 13, *ARMS]] = np.eye(5)[[3, 0, 0, 0, 0]]
    sim.energy2 = sim.total()
    assert sim.energy2 == 126 and not sim.electric.any()
    sim.check()
    return sim


def fund(sim, j):
    if j != 1:
        for a, b in [(1, 0), (0, j)]:
            op = event(sim, sorted((a, b)), int(a > b), "reserve")
            row, _ = sim.compare(op, Branch((0, 0)))
            assert row["outcome"] == "transferred"
    assert sim.reserve2[0] == sim.reserve2[j] == 7


def tag_span(sim, j, s, turns, ready):
    """Either launch now or first compare j to one of its two other single peers."""
    peers = []
    for edge, (a, b) in enumerate(sim.mesh.pair):
        if j in (a, b) and 0 not in (a, b):
            assert sim.load[a] == sim.load[b] == 1
            peers.append(int(sim.mesh.port[edge]))
    assert len(set(peers)) == 2
    i = event(sim, (0, j), int(s < 0)).index
    # j is upper, so receives the adjoint of the departure turn before the swap.
    end = (turns[int(sim.mesh.port[i]), s] @ ready)[[0, 3]]
    stack = np.vstack([end] + [end @ turns[p, t] @ ready for p, t in product(peers, (-1, 1))])
    # Certify injectivity for arbitrary complex incoming rays by realification.
    re = np.array([[x.real for x in row] for row in stack], dtype=object)
    im = np.array([[x.imag for x in row] for row in stack], dtype=object)
    current.certify_span(np.block([[re, -im], [im, re]]))
    margin = float(np.linalg.svd(current.as_complex(stack), compute_uv=False)[-1])
    assert margin > 0.03
    return margin


def unique_return(sim, back):
    """Sum the next local lottery, including all face/payee choices."""
    mass = F()
    options = 0
    changing = []
    for kind, probability in zip(("load", "face", "reserve"), d.OFFER_WEIGHTS, strict=True):
        count = len(sim.face_homes) if kind == "face" else len(sim.mesh.pair)
        for index in range(count):
            homes = sim.actors(d.Opportunity(kind, index, 0))
            for choice in range(len(homes)):
                op = d.Opportunity(kind, index, choice)
                if 0 in homes:
                    mass += F(str(probability)) / (count * len(homes))
                    options += 1
                row = deepcopy(sim).apply(op)
                if row["before"] != row["after"]:
                    changing.append(op)
    assert changing == [back] and options == 27
    assert mass == touch(sim, {0}) == F(11, 80)
    assert F(13, 1200) / mass == WEIGHT


def launch(sim, j, s, tag):
    sim = deepcopy(sim)
    out = event(sim, (0, j), int(s < 0))
    row, replies = sim.compare(out, Branch((0, 0, 2, tag)))
    assert row["outcome"] == "odd" and replies[-1]["home"] == 0
    assert np.all(sim.reserve2 == 6) and sim.electric[out.index] == -s
    assert sim.load[j] == 1 + s and sim.load[0] == 1
    np.testing.assert_allclose(abs(sim.hands[0] @ d.basis(0)[:, tag]), 1, atol=1e-12, rtol=0)
    back = event(sim, (0, j), int(s > 0))
    if tag == 0:
        unique_return(sim, back)
    return sim, back


def native(sim, j, s, tag):
    sim, back = launch(sim, j, s, tag)
    branches, undo = pair_branches(sim, back)
    assert undo["after"]["reserve2"] == [7, 7] and undo["after"]["electric"] == [0]
    psi = np.kron(sim.hands[0], sim.hands[j])
    outcome = np.zeros(5)
    wait = 0.0
    for key, k in branches.items():
        p = np.linalg.norm(k @ psi) ** 2
        if len(key) == 4:
            outcome[key[-1]] += p
        else:
            wait += p
    np.testing.assert_allclose(sum(outcome) + wait, 1, atol=1e-12, rtol=0)
    # Exercise the actual analyser for each terminal work label, retaining all phases.
    executable = np.zeros(5)
    for work in range(3):
        trial = deepcopy(sim)
        record, readings = trial.compare(back, Branch((0, 0, work)))
        assert record["after"] == undo["after"] and readings[-1]["home"] == j
        factor = np.prod(
            [v["probabilities"][m] for v, m in zip(readings[:3], (0, 0, work), strict=True)]
        )
        executable += factor * np.array(readings[-1]["probabilities"])
    np.testing.assert_allclose(executable, outcome, atol=1e-12, rtol=0)
    outcome *= float(WEIGHT)
    np.testing.assert_allclose(sum(outcome), HIT, atol=1e-12, rtol=0)
    return outcome


def trial(graph, j, s, turns, ready):
    sim = opening(graph, s)
    fund(sim, j)
    margin = tag_span(sim, j, s, turns, ready)
    i = event(sim, (0, j), int(s > 0)).index
    u = d.pulse(int(sim.mesh.port[i]), s * pi / 6)
    reference = 1 if j % 2 == 0 else 1j
    visibility = sum(m[0, 0] * m[3, 3] for m in WORK)
    b = u[0, 0].conjugate() * u[3, 3] * reference.conjugate() * np.exp(-1j * d.BETA * d.GAMMA)
    response = float(WEIGHT) * PD * sqrt(P0 * PD) * visibility * np.array([b.real, -s * b.imag])
    nonzero = float(WEIGHT) * PD * (P0 * abs(u[0, 0]) ** 2 + PD * abs(u[3, 3]) ** 2) / 2

    def distribution(angle):
        mu = response @ [cos(angle), sin(angle)]
        return np.array([(nonzero + mu) / 2, 1 - nonzero, (nonzero - mu) / 2])

    expected = distribution(THETA)
    readings = []
    for tag in (0, 3):
        p = native(sim, j, s, tag)
        np.testing.assert_allclose([p[tag], 1 - p[0] - p[3], p[3 - tag]], expected, atol=1e-12, rtol=0)
        readings.append(p[tag] - p[3 - tag])
    controls = {}
    for name, theta in (("deleted", 0), ("reversed", -THETA)):
        q = distribution(theta)
        assert min(q) > 0
        affinity = float(sum(np.sqrt(expected * q)))
        assert 0 < affinity < 1
        controls[name] = dict(mean=float(q[0] - q[2]), affinity=affinity)
    return dict(
        receiver=j,
        minimum_singular_value=margin,
        response=response.tolist(),
        plus_zero_minus=expected.tolist(),
        mean=float(np.mean(readings)),
        turn_phase=float(np.angle(u[0, 0].conjugate() * u[3, 3])),
        controls=controls,
    )


def unknown_reference(panels):
    """Eliminate one arbitrary sign-independent phase for each arm."""
    eps = 0.0001  # hypothetical absolute uncertainty on normalized means
    arms = []
    for a, b in zip(*(p["arms"] for p in panels), strict=True):
        eta = a["turn_phase"]
        assert abs(eta + b["turn_phase"]) < 1e-12
        x, y = (r["mean"] / np.linalg.norm(r["response"]) for r in (a, b))
        # Each inverse cosine has this Lipschitz bound over the entire error box.
        bound = sum(eps / sqrt(1 - (abs(t) + eps) ** 2) for t in (x, y)) / 2
        candidates = sorted(
            ((i * acos(x) + k * acos(y)) / 2 - eta) % pi for i, k in product((-1, 1), repeat=2)
        )
        assert bound < candidates[0] and candidates[-1] + bound < pi
        arms.append(dict(receiver=a["receiver"], alternatives=candidates, error_bound=bound))

    # Determine the angle class on 1 and 4 only, then test 6.
    def compatible(left, right):
        return [
            (x, y)
            for x, y in product(left["alternatives"], right["alternatives"])
            if abs(x - y) <= left["error_bound"] + right["error_bound"]
        ]

    pairs = compatible(arms[0], arms[1])
    assert len(pairs) == 1
    estimate = sum(pairs[0]) / 2
    assert abs(estimate - THETA) < 1e-12
    held = compatible(arms[0], arms[2])
    assert len(held) == 1 and abs(held[0][1] - estimate) < 1e-12
    return dict(normalized_tolerance=eps, arms=arms, inferred_mod_pi=estimate)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = d.graph()
    turns, _, ready, _ = current.frame()
    panels = []
    for s in (1, -1):
        arms = [trial(graph, j, s, turns, ready) for j in ARMS]
        a = np.array([r["response"] for r in arms])
        signal = np.array([r["mean"] for r in arms])
        fit = np.linalg.solve(a[:2], signal[:2])
        theta = atan2(fit[1], fit[0])
        held = float(a[2] @ fit)
        np.testing.assert_allclose([theta, held, fit @ fit], [THETA, signal[2], 1], atol=1e-12, rtol=0)
        panels.append(
            dict(
                sign=s,
                arms=arms,
                recovered_angle=theta,
                predicted_at_6=held,
                condition_number=float(np.linalg.cond(a[:2])),
            )
        )
    # A conservative family bound for the two fixed controls on arm 1 for both signs.
    rho = max(q["affinity"] for p in panels for q in p["arms"][0]["controls"].values())
    n = ceil(log(0.001 / 4) / log(rho))
    assert 4 * rho**n <= 0.001
    return dict(
        first_question_return=HIT,
        return_setting=str(WEIGHT),
        panels=panels,
        unknown_reference=unknown_reference(panels),
        markers_per_sign_at_1=n,
        false_decision_bound=4 * rho**n,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Return phase receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
