"""Read the next displacement or cancellation at 6, summing all holds and waits."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import cycle
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
AGES = (1, 2, 10, 20, 50, 75, 101)


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def launch(graph, sign, close):
    reference, op, weight, turn = cycle.launch(graph, sign)
    if not close:
        return reference, op, weight, turn
    # Change only the position of the opposite load before launch.
    start = cycle.opening(graph, sign)
    start.initial[13] = start.load[13] = 1
    start.initial[15] = start.load[15] = 1 - sign
    start.check()
    probability = 0.0
    for work in range(3):
        sim = deepcopy(start)
        key = (0, 0, work, 4)
        row, reports = sim.compare(op, Branch(key))
        assert row["outcome"] == "odd" and row["after"]["load"] == [1, 1 + sign]
        for h in (0, 6):
            check(cycle.density(sim.hands[h]), cycle.density(reference.hands[h]))
        probability += np.prod(
            [r["probabilities"][k] for r, k in zip(reports, key, strict=True)]
        )
    check(probability * law.OFFER_WEIGHTS[0] / 60 / float(touch(sim, {0, 6})), weight)
    return sim, op, weight, turn


def exits(sim, op, close):
    """Check every setting under joint readiness before the first exit."""
    assert np.all(sim.reserve2 == 6) and sim.load[0] == 1
    assert np.count_nonzero(sim.electric) == 1
    counts = {}
    for kind, total, settings in (("load", 30, 2), ("reserve", 30, 2), ("face", 12, 5)):
        for address, bit in product(range(total), range(settings)):
            offer = law.Opportunity(kind, address, bit)
            row = deepcopy(sim).apply(offer)
            result = row["outcome"]
            homes = sim.actors(offer)
            counts[result] = counts.get(result, 0) + 1
            if result == "odd":
                assert address == op.index
                assert (row["before"] == row["after"]) == (bit == op.choice)
            elif result == "strict":
                assert close and homes == (6, 15)
            else:
                assert row["before"] == row["after"]
                if kind == "load" and 6 in homes:
                    assert result == "insufficient_reserve"
    assert sum(counts.values()) == 180 and counts["odd"] == 2
    assert counts.get("strict", 0) == 2 * close
    return counts


def effect(sim, op, strict):
    """Pull back the actual terminal detector, summing unused instrument labels."""
    assert sim.actors(op) == ((6, 15) if strict else (0, 6))
    channel, record = pair_branches(sim, op)
    after = deepcopy(sim)
    assert after.apply(op) == record
    # Apply the pair instrument to arbitrary triplet input AFTER the tick.
    # Divide out the two ready amplitudes already in the tick and its hazard.
    _, (ready, _) = sim.readiness_amplitudes(sim.store_levels(6))
    triplet = np.eye(5, dtype=complex)[:, :3] / ready[:, None]
    peer = (cycle.BASIS[4] / ready)[:, None]
    back = np.kron(triplet, peer) if strict else np.kron(peer, triplet)
    if strict:
        assert after.load[6] == after.load[15] == 1
    else:
        assert after.load[0] == sim.load[6] and after.reserve2[0] == 7
        price = after.readiness_amplitudes(after.store_levels(0))[0]
        detector = np.kron(np.diag(price), np.eye(5))
    total = np.zeros((3, 3), complex)
    measured = total.copy()
    for key, kraus in channel.items():
        if key[:2] != (0, 0):
            continue
        k = kraus @ back
        total += k.conj().T @ k
        if strict:
            if key[3] == 0:  # work label 0 at 15, all other labels summed
                measured += k.conj().T @ k
        else:
            measured += k.conj().T @ detector @ k
    check(total, np.eye(3))
    return measured


def check_words(sim, op, detectors):
    """Run the actual conditional simulator as a separate detector check."""
    for word in ("", "H", "WRHWR", "HHWH"):
        start = deepcopy(sim)
        for symbol in word:
            if symbol == "H":
                row, _ = start.compare(op, Branch((0, 0)))
                assert row["outcome"] == "odd" and row["before"] == row["after"]
            else:
                skip = event(start, (6, 16), 0)
                row, _ = start.compare(skip, Branch((int(symbol == "W"), 1)))
                assert row["outcome"] == "waiting"
        _, (ready, _) = start.readiness_amplitudes(start.store_levels(6))
        ray = (ready * start.hands[6])[:3]
        ray /= np.linalg.norm(ray)
        test = deepcopy(start)
        row, _ = test.compare(event(test, (0, 6), 1 - op.choice), Branch((0, 0)))
        assert row["outcome"] == "odd" and test.load[6] == 1
        expected = np.vdot(ray, detectors["return"] @ ray)
        check(cycle.binary(test, test.hands[0], 0), expected)
        if "cancel" in detectors:
            score = 0.0
            for bit in (0, 1):
                test = deepcopy(start)
                row, answers = test.compare(event(test, (6, 15), bit), Branch((0, 0)))
                assert row["outcome"] == "strict"
                assert answers[3]["home"] == 15 and answers[3]["kind"] == "work"
                score += answers[3]["probabilities"][0] / 2
            check(score, np.vdot(ray, detectors["cancel"] @ ray))


def modes(u, alpha, step, initial, detectors):
    """Independently reduce to the active two levels and find visible modes."""
    basis = np.eye(3, dtype=complex)[:, :2]
    basis[1:, 1] = u[1:, 0] / np.linalg.norm(u[1:, 0])
    reduced = basis.conj().T @ u @ basis
    check(u @ basis, basis @ reduced)
    tick = np.diag(step[:2, :2].reshape(-1))
    hold = np.kron(reduced.conj().T, reduced.T)
    conditional = ((1 - alpha) * np.eye(4) + alpha * hold) @ tick
    roots, vectors = np.linalg.eig(conditional)
    # Order by type, independently of LAPACK output order.
    ids = [np.argmin(abs(roots - 1)), np.argmax(roots.imag), np.argmin(roots.imag)]
    ids.append(next(i for i in range(4) if i not in ids))
    roots, vectors = roots[ids], vectors[:, ids]
    one, z, other, decay = roots
    check([one, z.conjugate(), decay.imag], [1, other, 0])
    assert 0 < decay.real < 1 and 0 < abs(z) < 1 and z.imag > 0
    start = basis.conj().T @ initial @ basis
    coordinates = np.linalg.solve(vectors, start.reshape(-1))
    predictions, amplitudes = {}, {}
    for name, detector in detectors.items():
        reduced = basis.conj().T @ detector @ basis
        coeff = reduced.T.reshape(-1) @ tick @ vectors * coordinates
        assert abs(coeff[1]) > 1e-4
        predictions[name] = np.array([coeff @ (roots**k) for k in range(max(AGES))])
        amplitudes[name] = dict(
            limit=float(coeff[0].real),
            decay_weight=float(coeff[3].real),
            cosine=float(2 * coeff[1].real),
            sine=float(-2 * coeff[1].imag),
        )
    return predictions, dict(
        radians_per_tick=float(np.angle(z)),
        modulus=float(abs(z)),
        real_decay=float(decay.real),
        coefficients=amplitudes,
    )


def panel(graph, sign, close):
    sim, op, weight, turn = launch(graph, sign, close)
    counts = exits(sim, op, close)
    ratio = Fraction(str(law.OFFER_WEIGHTS[0])) / 30 / touch(sim, {6})
    assert ratio == Fraction(26, 165)
    p, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(6))
    step = np.outer(ready, ready.conj()) / (1 - np.outer(wait, wait))
    step = step[:3, :3]
    check(np.diag(step), 1)
    check(np.angle(step[0, 1]), law.BETA)
    check(p[3], p[4])
    h = float(ratio) * p[4]
    hazard = h * (0.5 + close)
    alpha = h / (2 * (1 - hazard))
    u = turn[:3, :3]
    # The carrier is at the upper-numbered end. Holding inverts the launch,
    # moving repeats it, with only a common phase from the triplet link.
    check(law.pulse(sim.mesh.port[op.index], (2 * op.choice - 1) * pi / 6), turn)
    back = event(sim, (0, 6), 1 - op.choice)
    output = effect(sim, back, False)
    check(output, u.conj().T @ np.diag(p[:3] * np.exp(-law.BETA / 2)) @ u)
    detectors = {"return": output}
    if close:
        total = np.zeros((3, 3), complex)
        for bit in (0, 1):
            cancel = event(sim, (6, 15), bit)
            w = law.pulse(sim.mesh.port[cancel.index], (2 * bit - 1) * pi / 6)[:3, :3]
            expected = (1 - law.STRENGTH) / 3 * np.eye(3)
            expected = expected + law.STRENGTH * cycle.density(w[0].conj())
            actual = effect(sim, cancel, True)
            check(actual, expected)
            total += actual / 2
        detectors["cancel"] = total
    check_words(sim, op, detectors)
    rho = cycle.density(sim.hands[6, :3])
    erased = rho.copy()
    erased[0, 1:] = erased[1:, 0] = 0
    predicted, spectrum = modes(u, alpha, step, rho, detectors)
    states = np.stack((rho, erased, rho))
    samples = []
    for n in range(1, max(AGES) + 1):
        states *= step
        for name, detector in detectors.items():
            value, dephased, no_hold = np.trace(
                states @ detector, axis1=1, axis2=2
            ).real
            check(value, predicted[name][n - 1])
            if n in AGES:
                mass = (
                    weight
                    * (1 - hazard) ** (n - 1)
                    * h
                    / (2 if name == "return" else 1)
                )
                samples.append(
                    dict(
                        ticks=n,
                        exit=name,
                        per_opening=float(mass),
                        reading=float(value),
                        erased=float(dephased),
                        no_earlier_hold=float(no_hold),
                        excess_per_opening=float(mass * (value - dephased)),
                    )
                )
        # The third control additionally selects absence of any earlier hold.
        states[:2] = (1 - alpha) * states[:2] + alpha * u.conj().T @ states[:2] @ u
        check(np.trace(states, axis1=1, axis2=2), 1)
    return dict(
        sign=sign,
        opposite=15 if close else 13,
        settings=counts,
        launch=float(weight),
        exit_hazard=float(hazard),
        hold_given_no_exit=float(alpha),
        unturned_angle=float(np.angle(step[0, 1])),
        unturned_modulus=float(abs(step[0, 1])),
        modes=spectrum,
        samples=samples,
    )


def wait_words(graph):
    """Verify the nine diagonal Kraus words used in the general argument."""
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    sim.load[0] = sim.initial[0] = 2
    op = event(sim, (0, 6), 0)
    scores = [0, 1, 3]
    ix = [5 * a + b for a, b in product(scores, repeat=2)]
    examples = []
    for q, r in [(3, 3), (3.5, 19), (19, 19)]:
        sim.reserve2[[0, 6]] = [2 * q, 2 * r]
        sim.energy2 = sim.total()
        branches, _ = pair_branches(sim, op)
        ww, wr, rw = [np.diag(branches[k])[ix] for k in ((1, 1), (1, 0), (0, 1))]
        words = np.column_stack(
            [rw * ww ** (n - b) * wr**b for n in (2, 3, 4) for b in (0, 1, 2)]
        )
        assert np.linalg.matrix_rank(words) == 9
        np.testing.assert_allclose(
            words @ np.linalg.solve(words, np.ones(9)), np.ones(9), atol=1e-9, rtol=0
        )
        examples.append(dict(holder=q, peer=r, rank=9))
    return examples


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    panels = [panel(graph, s, close) for close in (False, True) for s in (1, -1)]
    angles = [p["modes"]["radians_per_tick"] for p in panels]
    assert min(angles) > law.BETA + 0.005 and len(set(round(a, 3) for a in angles)) == 4
    return dict(checked_ages=max(AGES), panels=panels, wait_words=wait_words(graph))


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text(encoding="utf-8"))):
        raise ValueError("First return comparison changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
