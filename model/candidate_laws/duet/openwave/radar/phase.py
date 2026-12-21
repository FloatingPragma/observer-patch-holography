"""Two motion readings at 5 predict a third after a different port turn."""

from copy import deepcopy
import json
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from .volume import BASIS, EDGE, close, operate, release, trial, instrument, read

OUT = Path(__file__).with_suffix(".json")


def return_word(sim):
    """Success probabilities of the forward payment and the first two payments."""
    one = trial(sim, *EDGE, "reserve")
    nxt = deepcopy(sim)
    outcome, prob, _ = operate(nxt, *EDGE, "reserve", (0, 0))
    assert outcome == "transferred"
    close(prob, one)
    back = trial(nxt, *EDGE[::-1], "reserve")
    return [one, one * back]


def calibrate():
    # Score 0, 1 or gamma at 5, the same upper ray at 15 every time.
    readings = [return_word(release("A", "A", hand=BASIS[i])[0]) for i in (0, 1, 3)]
    first, both = np.array(readings).T
    close(both, first**2)
    M = np.array([np.ones(3), first, both])
    assert np.linalg.det(M) > 0
    t = (first[1] - first[0]) / (first[2] - first[0])
    mixed = sqrt(1 - t) * BASIS[0] + sqrt(t) * BASIS[3]
    projected = []
    neighbours, _, vectors, inverse = instrument()
    for hand in (BASIS[1], mixed):
        sim, _ = release("A", "A", hand=hand)
        W = np.array(
            [
                [trial(sim, i, j, "reserve") for j in row]
                for i, row in enumerate(neighbours)
            ]
        )
        projected.append((W, *read(W, vectors, inverse)))
    for a, b in zip(*projected, strict=True):
        close(a, b)
    pair = return_word(sim)
    close(pair[0], first[1])
    close(pair[1] - both[1], (first[1] - first[0]) * (first[2] - first[1]))
    close(np.linalg.solve(M, [1, *pair]), [1 - t, 0, t])
    return (
        M,
        projected[0][1],
        dict(
            standards=readings,
            upper_fraction=float(t),
            mixture=pair,
            excess=float(pair[1] - both[1]),
        ),
    )


def probe(sim, peer, choice, hold=False):
    """Both receipts at the same endpoints. Retain the probability of the prefix."""
    trial_sim = deepcopy(sim)
    homes = sorted((5, peer))
    op = event(trial_sim, homes, choice)
    key = tuple(int(hold and i == peer) for i in homes)
    record, answers = trial_sim.compare(op, Branch(key))
    assert record["outcome"] == ("waiting" if hold else "quiet")
    prob = np.prod([r["probabilities"][k] for r, k in zip(answers, key, strict=True)])
    return float(prob * trial(trial_sim, 5, peer, "reserve"))


def effect(peer, choice, partner):
    # The partner rate comes only from the outward motion calibration.
    standard, _ = release("A", "A")
    pair = sorted((5, peer))
    op = event(standard, pair, choice)
    port = standard.mesh.port[op.index]
    turn = law.pulse(port, (2 * choice - 1) * pi / 6)
    if pair[1] == 5:
        turn = turn.conj().T
    store = 3.5 - law.SCORES
    ready = np.exp(-law.BETA * store)
    K = np.diag(np.sqrt(ready) * np.exp(1j * law.BETA * store))
    full = turn @ K
    H = partner**2 * full.conj().T @ np.diag(ready) @ full
    close(H, H.conj().T)
    return H


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    M, clocks, comparison = calibrate()
    settings = [(15, 0), (15, 1), (1, 0), (1, 1)]
    H = np.array([effect(i, k, clocks[i]) for i, k in settings])
    response = np.stack((H[:, 0, 1].real, -H[:, 0, 1].imag), axis=1)
    assert np.linalg.matrix_rank(response[:2]) == 2
    parallel = response[0] / np.linalg.norm(response[0])
    across = np.array([-parallel[1], parallel[0]])
    rows = {}
    for name, direction in (
        ("parallel", parallel),
        ("perpendicular", across),
        ("other", np.array([0.6, 0.8])),
    ):
        for sign in (1, -1):
            x = sign * direction
            alpha = 0.5 if name != "other" else 0.3
            hand = sqrt(1 - alpha) * BASIS[0] + sqrt(alpha) * complex(*x) * BASIS[1]
            sim, _ = release("A", "A", hand=hand)
            pair = return_word(sim)
            population = np.linalg.solve(M, [1, *pair])
            close(population, [1 - alpha, alpha, 0])
            # Only the first edge enters the reconstruction.
            base = H[:, [0, 1, 3], [0, 1, 3]].real @ population
            data = [probe(sim, *s) for s in settings[:2]]
            fitted = np.linalg.solve(response[:2], data - base[:2])
            np.testing.assert_allclose(
                fitted, 2 * sqrt(alpha * (1 - alpha)) * x, atol=1e-10, rtol=0
            )
            forecast = base[2:] + response[2:] @ fitted
            held = [probe(sim, *s) for s in settings[2:]]
            close(forecast, held)
            rows[name + ("+" if sign == 1 else "-")] = dict(
                direct=pair,
                first_edge=data,
                coherence=fitted.round(8).tolist(),
                forecast=forecast.tolist(),
                observed=held,
                diagonal=base[2:].tolist(),
                hold=probe(sim, 15, 0, hold=True),
            )
        pos, neg = rows[name + "+"], rows[name + "-"]
        for key in ("hold", "direct", "diagonal"):
            close(pos[key], neg[key])
        close((np.array(pos["observed"]) + neg["observed"]) / 2, pos["diagonal"])
    left, right = rows["perpendicular+"], rows["perpendicular-"]
    close(left["first_edge"][0], right["first_edge"][0])
    assert abs(left["first_edge"][1] - right["first_edge"][1]) > 1e-3
    assert abs(left["observed"][0] - right["observed"][0]) > 5e-3
    return dict(
        return_test=comparison,
        response=response.tolist(),
        condition=float(np.linalg.cond(response[:2])),
        population_condition=float(np.linalg.cond(M)),
        cases=rows,
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Predictions from two motion readings changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
