"""Opposite crossing phases with every electric port sum held fixed."""

from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import meter
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

INNER = (0, 1, 2, 3, 4, 6, 7, 16)
OUT = Path(__file__).with_suffix(".json")


def start(s, t, k, graph):
    mesh, D, _ = graph
    e = D.T @ np.isin(range(20), INNER).astype(int)
    delta = D @ e
    writers = np.flatnonzero(e)
    assert len(writers) == 6 and len(set(mesh.pair[writers].ravel())) == 12
    assert delta[0] == delta[10] == 0
    load = 1 - s * delta
    load[0], load[10] = 1 - t, 1 + t
    sim = law.ExponentialRepair(load, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 10]] = 8
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    if k is not None:
        sim.hands[10] = law.OPENING
        sim.hands[10, 3:] *= 1j**k
    sim.check()
    return sim, writers, e


def write(s, t, k, graph):
    sim, writers, e = start(s, t, k, graph)
    for j in writers:
        op = law.Opportunity("load", int(j), 0)
        rec, _ = sim.compare(op, Branch((0, 0, 2, 2, 4, 4)))
        assert rec["outcome"] == "strict"
    np.testing.assert_array_equal(sim.electric, s * e)
    assert not (sim.cycles.T @ sim.electric).any()
    assert sum(sim.reserve2 == 7) == 12
    return sim


def strict_detector(sim, op):
    a, b = sim.actors(op)
    psi = np.kron(sim.hands[a], sim.hands[b])
    branches, rec = pair_branches(sim, op)
    assert rec["outcome"] == "strict"
    joint = np.zeros((3, 3, 5, 5))
    for key, kraus in branches.items():
        if key[:2] == (0, 0):
            joint[key[2:]] = np.linalg.norm(kraus @ psi) ** 2
    approved = joint.sum()
    joint /= approved
    tags = joint.sum(axis=(0, 1, 3))
    # The opposite sign stays in the upper block. Its strict minus sign
    # acts locally on the new arrival, so the terminal hands factor.
    direct = np.zeros(5)
    for i in range(3):
        check = deepcopy(sim)
        receipt, answers = check.compare(op, Branch((0, 0, i, 2)))
        assert answers[4]["home"] == a
        direct += answers[2]["probabilities"][i] * np.array(answers[4]["probabilities"])
        assert receipt["after"] == rec["after"]
        assert (check.load == 1).all()
        while max(abs(check.cycles.T @ check.electric)) > 2:
            j = int(np.argmax(abs(check.cycles.T @ check.electric)))
            check.compare(law.Opportunity("face", j, 0), Branch((0,) * 5))
        check.check()
    np.testing.assert_allclose(direct, tags, atol=2e-12, rtol=0)
    joint[:, :, 0, :] += joint[:, :, 3, :]
    return tags, float(approved), joint[:, :, [0, 1, 2, 4], :], rec


def crossing(s, t, k, graph, C, G, K):
    sim = write(s, t, k, graph)
    D = sim.divergence
    for a, b, q in ((0, 6, -t), (10, 15, t)):
        op = event(sim, (a, b), int(q < 0))
        rec, _ = sim.compare(op, Branch((0, 0, 2, 4)))
        assert rec["outcome"] == "odd" and rec["before"]["electric"] == [0]
    op = event(sim, (6, 15), 0)
    assert sim.snapshot(op) == dict(load=[1 - t, 1 + t], reserve2=[7, 7], electric=[s])
    rho = C.T @ sim.electric
    longitudinal = C @ K @ rho
    transverse = 2 * D.T @ G @ (sim.load - sim.initial)
    # Recover the crossing from the home displacement and the port reading.
    inferred = int(longitudinal[op.index] + transverse[op.index])
    assert inferred == 120 * s
    tags, approved, coarse, receipt = strict_detector(sim, op)
    gain = (sum(receipt["after"]["reserve2"]) - 14) // 2
    assert 2 - gain == 1 + 2 * t * s
    info = dict(
        s=s,
        t=t,
        charges=rho.tolist(),
        cost=int(sim.electric @ sim.electric),
        excess=int(sim.reserve2.sum() - 120),
        longitudinal_times120=int(longitudinal[op.index]),
        transverse_times120=int(transverse[op.index]),
        approved=approved,
        net_credit=gain,
    )
    return info, tags, coarse


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    D, C, A, G, K, _ = meter.operators()
    graph = law.graph()
    np.testing.assert_array_equal(D, graph[1])
    panels = []
    for t in (1, -1):
        z = []
        for s in (1, -1):
            rows = []
            for k in (0, 1, 2, 3, None):
                info, tags, coarse = crossing(s, t, k, graph, C, G, K)
                if k is None:
                    if s == 1:
                        sharp = tags
                    np.testing.assert_allclose(sharp, tags, atol=2e-12, rtol=0)
                    break
                if k == 0:
                    setup = info
                assert same(info, setup)
                if s == 1 and k == 0:
                    ref = coarse
                    common = info
                np.testing.assert_allclose(coarse, ref, atol=2e-12, rtol=0)
                for key in (
                    "charges",
                    "cost",
                    "excess",
                    "approved",
                    "longitudinal_times120",
                ):
                    assert same(info[key], common[key])
                rows.append(tags)
            rates = np.array(rows)
            x = rates[:, 0] - rates[:, 3]
            u = (x[0] - x[2] + 1j * (x[1] - x[3])) / 2
            np.testing.assert_allclose(
                x, [u.real, u.imag, -u.real, -u.imag], atol=2e-12, rtol=0
            )
            assert abs(u) > 0.01
            z.append(u)
            panels.append(
                dict(
                    **setup,
                    contrast=x.tolist(),
                    tags=rates.tolist(),
                    upper=sharp.tolist(),
                )
            )
        np.testing.assert_allclose(z[0] / z[1], np.exp(-5j / 9), atol=2e-12, rtol=0)
    return dict(inside=list(INNER), panels=panels)


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    for r in result["panels"]:
        print(
            r["s"],
            r["t"],
            r["net_credit"],
            r["longitudinal_times120"],
            r["contrast"][:2],
            r["tags"][0][0],
        )
