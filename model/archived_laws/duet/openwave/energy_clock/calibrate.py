"""Prepare the same late price and hand experiment without selecting detector outcomes."""

from math import pi
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import event, pair_branches
from model.candidate_laws.duet.receipts import same
from . import prepare, echo

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220340


def opening(edge, extra=False):
    a, b = edge
    loads = np.ones(20, int)
    loads[a], loads[b] = 0, 2
    sim = law.ExponentialRepair(loads, *prepare.graph())
    sim.reserve2.fill(6)
    if extra:
        assert 5 not in edge
        sim.reserve2[5] += 1
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    op = event(sim, edge, 0)
    turn = law.pulse(int(sim.mesh.port[op.index]), -pi / 6)[3:, 3:]
    sim.hands[a, 3:] = turn.conj().T[:, 1]
    sim.hands[b, 3:] = turn[:, 1]
    sim.hands /= np.linalg.norm(sim.hands, axis=1)[:, None]
    return sim, op


def certify(edge):
    a, b = edge
    sim, op = opening(edge)
    matrices, rec = pair_branches(sim, op)
    assert rec["outcome"] == "strict" and rec["before"]["electric"] == [0]
    psi = np.kron(sim.hands[a], sim.hands[b])
    weights = {}
    work = set()
    for key, K in matrices.items():
        ray = K @ psi
        weight = float(np.vdot(ray, ray).real)
        if any(key[:2]):
            assert np.linalg.norm(ray - psi * np.vdot(psi, ray)) < 1e-12
            weights["wait"] = weights.get("wait", 0) + weight
        elif key[-2:] == (4, 4):
            assert weight > 0
            work.add(key[2:4])
            weights["approved"] = weights.get("approved", 0) + weight
        else:
            assert weight < 1e-24
    assert len(work) == 9
    assert abs(weights["approved"] - echo.D**2) < 1e-12
    assert abs(sum(weights.values()) - 1) < 1e-12
    return len(matrices)


def trial(i, j, rng):
    sim, _ = opening(prepare.EDGES[i], True)
    answers = []
    contacts = list(prepare.word(i, j)) + [("transferred", 5, 19)]
    for kind, a, b in contacts:
        op = event(
            sim,
            tuple(sorted((a, b))),
            int(a > b),
            "load" if kind == "strict" else "reserve",
        )
        while True:
            result, reports = sim.compare(op, rng)
            answers.append([a, b, *[r["answer"] for r in reports]])
            if result["outcome"] != "waiting":
                break
        assert result["outcome"] == kind
    target = echo.launch(i, j)
    for key in ("load", "electric", "reserve2"):
        assert np.array_equal(getattr(sim, key), getattr(target, key))
    np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, rtol=0, atol=1e-12)
    return answers


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    n = sum(certify(tuple(pair)) for pair in prepare.graph()[0].pair.tolist())
    rng = np.random.Generator(np.random.Philox(SEED))
    return dict(
        branches=n,
        seed=SEED,
        approaches={i + j: trial(i, j, rng) for i in "AB" for j in "AB"},
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data["branches"], [len(records) for records in data["approaches"].values()])
