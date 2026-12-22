"""How well can a finite Duet history cycle the three local polarization axes?"""

from itertools import product
import json
from math import pi, prod, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch
from .. import phase_limit, turn_words
from ..frames import survey

PARTNERS = (6, 1, 4)  # ports 0, 1, 5 in cyclic order at home 0


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=3e-11)


def frame():
    """Identify the cycling action by conjugacy in measured coordinates."""
    data = json.loads(survey.OUT.read_text())["1"]["records"]
    base = survey.contrast(data["base_0"])
    check(base, survey.contrast(survey.table([0], 1)))
    holds = []
    for j in PARTNERS:
        h = survey.contrast(data[f"hold_0_{j}"])
        check(h, survey.contrast(survey.table([0], 1, extra=j)))
        holds.append(h @ np.linalg.inv(base))

    # Column stacking, so vec(C H) = (H^T ⊗ I) vec(C).
    system = np.vstack(
        [
            np.kron(h.T, np.eye(3)) - np.kron(np.eye(3), holds[(i + 1) % 3])
            for i, h in enumerate(holds)
        ]
    )
    _, values, adjoint = np.linalg.svd(system)
    assert values[-2] > 0.01 and values[-1] < 1e-11
    cycle = adjoint[-1].reshape(3, 3).T
    cycle /= np.cbrt(np.linalg.det(cycle))
    check(cycle @ cycle @ cycle, np.eye(3))
    check(np.trace(cycle), 0)
    for i, h in enumerate(holds):
        check(cycle @ h, holds[(i + 1) % 3] @ cycle)
    return base, holds, cycle


def sweep(steps, score, length):
    """Enlarge the physical alphabet to allow either sign at every step."""
    letters = [x for h in steps for x in (h, np.linalg.inv(h))]
    by_last = {-1: np.eye(letters[0].shape[0])[None, :, :]}
    best = [float(score(by_last[-1])[0])]
    counts = [1]
    for n in range(1, length + 1):
        by_last = {
            i: g @ np.concatenate([v for j, v in by_last.items() if j != (i ^ 1)])
            for i, g in enumerate(letters)
        }
        counts.append(sum(map(len, by_last.values())))
        assert counts[-1] == 6 * 5 ** (n - 1)
        best.append(float(max(best[-1], *(score(v).max() for v in by_last.values()))))
    return best, counts


def check_lift(best):
    """Independently compare the two-dimensional code in its original basis."""
    eye = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    target = (eye + 1j * (x + y + z)) / 2
    steps = [law.ports.pulse(p, pi / 6)[3:, 3:] for p in turn_words.PORTS]
    for i, h in enumerate(steps):
        check(target @ h @ target.conj().T, steps[(i + 1) % 3])

    def overlap(v):
        return abs(np.sum(target.conj() * v, axis=(-2, -1))) ** 2 / 4

    other, _ = sweep(steps, overlap, len(best) - 1)
    check(best, other)


def test_word(base, holds, cycle, score, length):
    """Physically available positive holds. Use a fresh native table for the best word."""
    best = 0.0
    for n in range(length + 1):
        for choices in product(range(3), repeat=n):
            image = np.eye(3)
            for i in choices:
                image = holds[i] @ image
            overlap = float(score(image))
            if overlap > best + 1e-11:
                best, word, predicted = overlap, choices, image
    answers = np.zeros((3, 3))
    weights = []
    for r, reader in enumerate(survey.CONTACTS[0]):
        for c, source in enumerate(survey.CONTACTS[0]):
            sim = survey.opening(0, 1)
            asks = list(survey.asks([0], 1, source, reader))
            asks[2:2] = [(0, PARTNERS[i], 1, "hold") for i in word]
            op, weight, _, _ = survey.traverse(sim, asks)
            rec, replies = sim.compare(op, Branch([0, 0]))
            assert rec["outcome"] == "strict" and replies[-1]["home"] == 6
            answers[r, c] = replies[-1]["probabilities"][4]
            weights.append(
                10**weight
                * (law.OFFER_WEIGHTS[0] / 60)
                * prod(q["probabilities"][0] for q in replies[:2])
            )
    check(2 * answers - 1, predicted @ base)
    check(score((2 * answers - 1) @ np.linalg.inv(base)), best)
    ideal = (1 + cycle @ base) / 2
    r, c = np.unravel_index(abs(answers - ideal).argmax(), answers.shape)
    assert abs(answers[r, c] - ideal[r, c]) > 0.05
    return dict(
        partners=[PARTNERS[i] for i in word],
        overlap=best,
        one_order_range=[float(min(weights)), float(max(weights))],
        probabilities=answers.tolist(),
        ideal=ideal.tolist(),
        source=survey.CONTACTS[0][c],
        reader=survey.CONTACTS[0][r],
        native=float(answers[r, c]),
        target=float(ideal[r, c]),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cert = turn_words.certificate(law.graph())
    factor = phase_limit.verify()["uniform_factor"]
    base, holds, cycle = frame()
    inverse = np.linalg.inv(cycle)

    def score(rotation):
        return (1 + np.trace(inverse @ rotation, axis1=-2, axis2=-1)) / 4

    check(score(cycle), 1)
    length = 7
    best, counts = sweep(holds, score, length)
    check_lift(best)
    assert 0.85457 < best[-1] < 0.85458
    control = test_word(base, holds, cycle, score, length)
    assert control["overlap"] <= best[-1] + 1e-11
    eta = 2 * (1 - best[-1]) / 5
    infidelity = 1e-6
    bound = factor ** (length + 1) / (1 - sqrt(5 * infidelity / 2) - infidelity / eta)
    assert 0 < bound < 1
    return dict(
        ports=cert["ports"],
        counts=counts,
        overlap=best,
        eta=eta,
        factor=factor,
        infidelity=infidelity,
        bound=bound,
        control=control,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
