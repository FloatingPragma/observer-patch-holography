"""Limits on a fixed home's and a moving sign's ready clock on Duet L0."""

from copy import deepcopy
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import free_invariants as free
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
GROUND, FIRST, _, UPPER, TOP = np.eye(5, dtype=complex)
MARK_TOUCH = 11 / 80


def loops(graph):
    """Two paths to the next mark, both returning to the same ledger."""
    sim = free.opening(graph, 1)
    chance = law.OFFER_WEIGHTS[2] / 60
    free.check(chance, 1 / 600)
    cases = []
    for h in range(20):
        free.check(float(touch(sim, {h})), MARK_TOUCH)
        i = next(k for k, edge in enumerate(sim.mesh.pair) if h in edge)
        cases.append((sim, h, i))

    # The incoming holder supplies the departure tick. At the next
    # comparison the marker is 6 with a different price.
    for sign in (1, -1):
        moved = free.opening(graph, sign)
        op = event(moved, (0, 6), int(sign < 0))
        record, _ = moved.compare(op, Branch((0, 0)))
        assert record["outcome"] == "odd" and moved.load[6] == 1 + sign
        cases.append((moved, 6, op.index))

    for sim, h, i in cases:
        op = law.Opportunity("reserve", i, 0)
        slot = sim.actors(op).index(h)
        finish = (0, 1) if slot == 0 else (1, 0)
        trial = deepcopy(sim)
        for key in ((1, 1), finish):
            row, _ = trial.compare(op, Branch(key))
            assert row["outcome"] == "waiting" and row["before"] == row["after"]
        ops, _ = pair_branches(sim, op)
        a = sqrt(chance) * ops[finish]
        b = a @ (sqrt(chance) * ops[1, 1])
        ready, wait = sim.readiness_amplitudes(sim.store_levels(h))[1]
        c = ready / wait
        levels = c[[0, 1, 3]]
        assert 0 < abs(levels[0]) < abs(levels[1]) < abs(levels[2])
        assert np.all(abs(np.diag(b)) > 0)
        ratio = np.diag(a) ** 2 / np.diag(b)
        expected = np.repeat(c, 5) if slot == 0 else np.tile(c, 5)
        free.check(ratio, expected)
        free.check(np.prod(ratio[:, None] - levels, axis=1), 0)
    return dict(
        named_homes=20,
        transferred_holders=2,
        reserve_chance=chance,
        waits_before_mark=[0, 1],
        powers=[3, 4, 5, 6],
        uniform_mark_lower=MARK_TOUCH * exp(-323 * law.BETA),
    )


def memory(graph, posterior):
    """A late mean prediction and a direct first-question reading on a restricted start."""
    d, t = exp(law.BETA * law.GAMMA), exp(law.BETA)
    weights = [r["upper"] for r in posterior]
    delta = weights[0] - weights[1]
    bounds = [delta * (d - t), delta * (d - 1)]
    assert 0 < bounds[0] < bounds[1]
    readings = {}
    for name, ray in (
        ("mixed_scores", (GROUND + UPPER) / sqrt(2)),
        ("D", UPPER),
        ("T", GROUND),
    ):
        records = []
        for mask in (0, 1):
            sim = free.opening(graph, 1)
            sim.hands[0] = ray
            # First question at both, with 6 waiting. Neither price changes.
            op = event(sim, (0, 6), 0, "reserve")
            row, reports = sim.compare(op, Branch((mask, 1)))
            assert row["outcome"] == "waiting"
            joint = (
                law.OFFER_WEIGHTS[2]
                / 60
                / float(touch(sim, {0, 6}))
                * reports[0]["probabilities"][mask]
                * reports[1]["probabilities"][1]
            )
            # Every next question at 0 uses the same readiness effect.
            _, next_reports = sim.compare(op, Branch((0, 1)))
            prob = next_reports[0]["probabilities"][0]
            answer = prob * exp(19 * law.BETA)
            w = weights[mask] if name == "mixed_scores" else float(name == "D")
            free.check(answer, 1 + w * (d - 1))
            records.append(
                dict(match_per_opening=joint, next_ready=prob, corrected=answer)
            )
        gap = records[0]["corrected"] - records[1]["corrected"]
        free.check(gap, bounds[1] if name == "mixed_scores" else 0)
        readings[name] = records
    return dict(
        upper=d,
        triplet_ceiling=t,
        posterior=weights,
        late_ready_minus_wait=bounds,
        first_comparison=readings,
    )


def blocked(graph):
    sim = free.opening(graph, 1)
    sim.reserve2[:] = law.MINIMUM2
    sim.hands[:] = TOP
    sim.energy2 = sim.total()
    count = 0
    for kind in ("load", "face", "reserve"):
        groups = sim.face_homes if kind == "face" else sim.mesh.pair
        for index, group in enumerate(groups):
            for bit in range(len(group)):
                op = law.Opportunity(kind, index, bit)
                result = deepcopy(sim).apply(op)
                assert result["before"] == result["after"]
                if 0 in group:
                    assert result["outcome"] in (
                        "stable",
                        "empty_reserve",
                        "insufficient_reserve",
                    )
                count += 1
    assert count == 180
    return sim


def release_read(sim, ray):
    """Supply one half per endpoint at the terminal probe, after the exposure."""
    trial = deepcopy(sim)
    trial.hands[0] = ray
    trial.reserve2[[0, 6]] += 1
    trial.energy2 = trial.total()
    launch = event(trial, (0, 6), 0)
    row, reports = trial.compare(launch, Branch((0, 0)))
    assert row["outcome"] == "odd" and trial.load[6] == 2
    prob = law.OFFER_WEIGHTS[0] / 60 / MARK_TOUCH
    prob *= reports[0]["probabilities"][0] * reports[1]["probabilities"][0]
    # Readiness at 6 comes before the choice can act. Sum every other answer.
    _, after = trial.compare(launch, Branch((1, 0)))
    return prob * after[1]["probabilities"][0]


def detector(graph):
    """Compare the native filter and a score-independent control at the same gap."""
    sim = blocked(graph)
    rates = [
        release_read(sim, ray)
        for ray in (
            GROUND,
            FIRST,
            (GROUND + FIRST) / sqrt(2),
            (GROUND + 1j * FIRST) / sqrt(2),
        )
    ]
    centre = sum(rates[:2]) / 2
    x, y = rates[2] - centre, rates[3] - centre
    assert abs(x) + abs(y) > 1e-5
    # Independently construct the joint probe effect from the calibrated settings.
    p, (a, b) = sim.readiness_amplitudes(sim.store_levels(0))
    probe = deepcopy(sim)
    probe.reserve2[[0, 6]] += 1
    index = event(probe, (0, 6), 0).index
    assert probe.mesh.port[index] == 0
    d, (m, _) = probe.readiness_amplitudes(probe.store_levels(0))
    step = law.pulse(0, -pi / 6) @ np.diag(m)
    effect = (13 / 165) * d[4] * step.conj().T @ np.diag(p) @ step
    free.check([(effect[0, 0] + effect[1, 1]) / 2, effect[0, 1]], [centre, x - 1j * y])
    z = a[1] * a[0].conjugate() / (1 - b[1] * b[0])
    flat = float((p[0] + p[1]) / 2)
    uniform_ready = np.sqrt(flat / p) * a
    blind = uniform_ready[1] * uniform_ready[0].conjugate() / flat
    free.check(blind, np.exp(-1j * law.BETA))
    free.check(z / abs(z), blind)
    assert 0 < abs(z) < 1

    # Independent one-mark sum on the native filter, with a tail bound.
    trial = deepcopy(sim)
    trial.hands[0] = (GROUND + FIRST) / sqrt(2)
    first = 0.0
    remaining = 1.0
    op = event(trial, (0, 6), 0, "reserve")
    for _ in range(20):
        ready = deepcopy(trial)
        _, yes = ready.compare(op, Branch((0, 1)))
        first += (
            remaining * yes[0]["probabilities"][0] * release_read(sim, ready.hands[0])
        )
        _, no = trial.compare(op, Branch((1, 1)))
        remaining *= no[0]["probabilities"][1]
    assert remaining < 1e-14
    free.check(first, centre + x * z.real + y * z.imag)
    rows = []
    for n in (0, 1, 25, 50, 100, 1005, 10053, 10103):

        def predict(r):
            phase = r**n
            return float(centre + x * phase.real + y * phase.imag)

        # Directly test the pure-phase control with the same terminal apparatus.
        direct = release_read(sim, (GROUND + blind**n * FIRST) / sqrt(2))
        free.check(predict(blind), direct)
        rows.append(dict(marks=n, native=predict(z), blind=predict(blind)))
    assert abs(rows[-1]["native"] - rows[-2]["native"]) < 1e-12
    assert abs(rows[-1]["blind"] - rows[-2]["blind"]) > 1e-5
    return dict(
        settings_checked=180,
        ready_ground=float(p[0]),
        ready_first=float(p[1]),
        blind_ready=flat,
        native_first_mark=first,
        omitted_wait_tail=remaining,
        gap=law.BETA,
        native_modulus=float(abs(z)),
        limit=centre,
        reference_readings=rates,
        per_opening=rows,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    fixed = free.verify()
    graph = law.graph()
    return dict(
        loops=loops(graph),
        prediction=memory(graph, fixed["observations"]["forecast_ready_wait"]),
        control=detector(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Marked Duet clock comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
