"""Predict a signed phase from observer 15's marks and the terminal tag at 6."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
TRAIL = (0, 1, 5, 19, 14, 10)
PAIR = (6, 15)
PORT = 5
NOISE = (1 - law.STRENGTH) / 3
V = NOISE + 2 * np.sqrt(NOISE * (NOISE + law.STRENGTH))
TURNS = [law.pulse(PORT, (2 * b - 1) * np.pi / 6).conj().T for b in (0, 1)]
FACTORS = np.array([-V * u[0, 0] * u[3, 3].conj() for u in TURNS])


def H(bit):
    """Complex analyser coefficient before the price and ready corrections."""
    return FACTORS[bit]


def visibility(ready, pT, pD, bit):
    """Blank-link response. Include the last approval in all three counts."""
    scale = 2 * np.sqrt(pT * pD) / (pT + pD)
    return H(bit) * scale * np.exp(1j * law.BETA * law.GAMMA * ready)


def mean(A, k, e):
    """Conditional expectation of tag zero minus tag three."""
    return np.real(A * (-1j) ** k * np.exp(-5j * e / 18))


def score(A, k, tag):
    """Average over the uniformly randomized k. A miss uses a tag outside 0..4."""
    y = np.where(tag == 0, 1, np.where(tag == 3, -1, 0))
    return 2 * y * 1j**k * np.conj(A)


def factors(marks):
    """(Reserve in halves, own ready flag) before each comparison at 15."""
    prices, ready = np.array(marks).T
    r = np.exp(-law.BETA * (prices[:, None] / 2 - np.array([0, law.GAMMA])))
    pT, pD = np.where(ready[:, None], r, 1 - r).prod(axis=0)
    return int(sum(ready)), float(pT), float(pD)


def prepare(graph, s, t, k, stage):
    """Legal examples. The independent lottery can supply many other histories."""
    load = np.ones(20, int)
    load[[0, 10, 6, 15]] = [1 + s, 1 - s, 1 - t, 1 + t]
    sim = law.ExponentialRepair(load, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[0] = 10
    sim.reserve2[list(TRAIL[1:-1]) + [6, 15]] = 7
    sim.energy2 = sim.total()
    eye = np.eye(5, dtype=complex)
    sim.hands[:] = eye[4]
    sim.hands[15] = (
        eye[0]
        if k == "T"
        else eye[3]
        if k == "D"
        else (eye[0] + 1j**k * eye[3]) / np.sqrt(2)
    )
    for i, j in zip(TRAIL[:-1], TRAIL[1:], strict=True):
        strict = j == 10
        bit = 0 if strict else int((i > j) == (s > 0))
        answers = (0, 0, 2, 2, 4, 4) if strict else (0, 0, 2, 4)
        rec, _ = sim.compare(event(sim, sorted((i, j)), bit), Branch(answers))
        assert rec["outcome"] == ("strict" if strict else "odd")
    marks = []

    def offer(op, wait, outcome):
        actors = sim.actors(op)
        answers = tuple(int(h == wait) for h in actors)
        rec, replies = sim.compare(op, Branch(answers))
        assert rec["outcome"] == outcome
        j = actors.index(15)
        marks.append(
            [rec["before"]["reserve2"][j], int(replies[j]["answer"] == "ready")]
        )

    marker = law.Opportunity("face", 4, 0)
    assert abs(sim.cycles[:, 4] @ sim.electric) <= 2
    if stage == "early":
        offer(marker, None, "stable")
    else:
        offer(marker, 15, "waiting")
        offer(law.Opportunity("face", 9, sim.face_homes[9].index(15)), None, "released")
        blocked = stage == "blocked"
        offer(
            law.Opportunity("face", 5, 0),
            0 if blocked else None,
            "waiting" if blocked else "released",
        )
        offer(event(sim, PAIR, 1, "reserve"), None, "transferred")
        offer(event(sim, PAIR, 1), 15, "waiting")
        offer(event(sim, PAIR, 0, "reserve"), 6, "waiting")
        offer(event(sim, PAIR, 0, "reserve"), None, "transferred")
    marks.append([int(sim.reserve2[15]), 1])
    return sim, marks


def terminal(sim, bit, e):
    """All terminal outcomes, direct native replay, and a no-link calculation."""
    op = event(sim, PAIR, bit)
    assert sim.mesh.port[op.index] == PORT and sim.electric[op.index] == e
    branches, rec = pair_branches(sim, op)
    assert rec["outcome"] == "strict"
    left, right = sim.hands[list(PAIR)]
    # The opposite input is upper, so cancelling its link is a global phase.
    # Precompensate the other input by the inverse of the arriving adjoint.
    link = np.exp(1j * e * np.array([1 / 3, 1 / 3, 1 / 3, -1 / 2, -1 / 2]) / 3)
    psi = np.column_stack([np.kron(left, right), np.kron(left, right * link)])
    tags = np.zeros((5, 2))
    for key, mat in branches.items():
        if key[:2] == (0, 0):
            tags[key[-2]] += np.sum(abs(mat @ psi) ** 2, axis=0)
    approved = tags.sum(axis=0)
    np.testing.assert_allclose(approved[0], approved[1], rtol=0, atol=2e-12)
    tags /= approved
    direct = np.zeros(5)
    for w in range(3):
        end = deepcopy(sim)
        rec, logs = end.compare(op, Branch((0, 0, w, 2)))
        assert rec["outcome"] == "strict" and np.all(end.load == 1)
        assert logs[4]["home"] == 6 and logs[4]["kind"] == "phase"
        direct += logs[2]["probabilities"][w] * np.array(logs[4]["probabilities"])
    np.testing.assert_allclose(direct, tags[:, 0], rtol=0, atol=2e-12)
    return tags, float(approved[0])


def components(z):
    return [float(z.real), float(z.imag)]


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    panels = []
    for stage, s, t, bit in product(
        ("early", "blocked", "late"), (1, -1), (1, -1), (0, 1)
    ):
        e = -s if stage == "late" else 0
        totals = np.zeros(2, complex)
        contrasts = []
        for k in (0, 1, 2, 3, "T", "D"):
            sim, marks = prepare(graph, s, t, k, stage)
            tags, approved = terminal(sim, bit, e)
            x = tags[0] - tags[3]
            if isinstance(k, str):
                np.testing.assert_allclose(x, 0, atol=2e-12, rtol=0)
                continue
            if k == 0:
                metadata = dict(marks=marks, approved=approved)
                A = visibility(*factors(marks), bit)
            assert same(dict(marks=marks, approved=approved), metadata)
            np.testing.assert_allclose(
                x, [mean(A, k, e), mean(A, k, 0)], atol=2e-12, rtol=0
            )
            totals += score(A, k, np.arange(5)) @ tags / 4
            contrasts.append(float(x[0]))
        rotation = totals / abs(A) ** 2
        np.testing.assert_allclose(
            rotation, [np.exp(-5j * e / 18), 1], atol=2e-12, rtol=0
        )
        panels.append(
            dict(
                stage=stage,
                s=s,
                t=t,
                bit=bit,
                e=e,
                **metadata,
                A=components(A),
                X=contrasts,
                rotation=components(rotation[0]),
                unlinked=components(rotation[1]),
            )
        )
    return dict(H=[components(h) for h in FACTORS], panels=panels)


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["H"])
