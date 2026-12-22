"""A static reading from terminal phase, release amounts and a quiet survey."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop
from model.candidate_laws.duet.openwave.settled import phase as ph
from model.candidate_laws.duet.openwave.writer import check, paths
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

HERE = Path(__file__).parent
SWEEP = (0, 1, 5, 4, 2, 3, 9, 8, 6, 7, 10, 11)


def layout(graph):
    D, C, d = check.layout()
    L = C.T @ C
    eye = np.eye(12, dtype=int)
    A = 5 * eye - L
    G = 16 * eye + (3 * eye + A) @ (3 * eye + A)
    assert np.array_equal(L @ G, 120 * eye - 10)
    assert set(SWEEP) == set(range(12))
    assert all(A[i, j] == 1 for i, j in zip(SWEEP, SWEEP[1:]))
    # Local seam reports follow the comparator's contact order. Orient
    # the face signs using the independently registered pentagons.
    contacts = paths.edges()
    C = C[[contacts.index(tuple(e)) for e in graph[0].pair], :]
    K = -np.array([0, 19, 27, 32, 34, 35])[d]
    assert np.array_equal(D @ D.T @ K, 60 * np.eye(20, dtype=int) - 3)
    target = F(int(K[8, 2] - K[8, 0] - K[1, 2] + K[1, 0]), 60)
    assert target == F(1, 12)
    return C, G, target


def survey(graph, C, G, s, t, payee):
    """Read released amounts and final signed face records only.

    A representative positive ready branch gives these same readings on
    every accepted history of the intervention. All attempts and tags
    relevant to the phase itself are treated in the other calculation.
    """
    sim, _ = ph.prepare(graph, s, t)
    sim.compare(event(sim, (3, 8), 0, "reserve"), Branch((0, 0)))
    for i, j in ((8, 3), (3, 2)):
        r, _ = sim.compare(loop.move(sim, i, j, t), Branch((0, 0, 2, 4)))
        assert r["outcome"] == "odd"

    def payment(k):
        r, _ = sim.compare(law.Opportunity("face", 0, k), Branch((0,) * 5))
        delta = sum(r["after"]["reserve2"]) - sum(r["before"]["reserve2"])
        assert delta % 2 == 0 and (r["outcome"] == "released") == (delta > 0)
        return delta // 2

    before = 0 if payee is None else payment(payee)
    r, _ = sim.compare(loop.move(sim, 2, 1, t), Branch((0, 0)))
    assert r["outcome"] == "strict"
    after = payment(0)
    f = np.zeros(12, dtype=int)
    for i in SWEEP:
        r, _ = sim.compare(law.Opportunity("face", i, 0), Branch((0,) * 5))
        assert r["outcome"] == "stable"
        signs = C[:, i][C[:, i] != 0]
        f[i] = signs @ r["before"]["electric"]
    assert f.sum() == 0 and max(abs(f)) <= 2
    J = F(int(f @ G @ f), 120)
    return dict(early=before, late=after, face=f.tolist(), J=str(J))


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    C, G, target = layout(graph)
    with (HERE / "phase_credit.json").open() as fp:
        credit = json.load(fp)
    # Held route in the previously checked orientation-flip calibration.
    held = {}
    for t in (1, -1):
        z = []
        for s in (1, -1):
            sim, _ = ph.prepare(graph, s, t)
            p, _ = ph.native(sim, t, (8, 3, 2, 1))
            z.append(ph.contrast(p))
        held[t] = round(float(np.angle(z[0] / z[1])) / (2 * credit["theta"]))
        assert held[t] == 1
    examples = []
    for s, payee in product((1, -1), (None, 4, 2, 1)):
        pairs = []
        for t in (1, -1):
            if payee is None:
                S = s * held[t]
            else:
                row = next(
                    r for r in credit["trials"] if (r["t"], r["payee"]) == (t, payee)
                )
                z0 = ph.contrast(np.asarray(row["reference"]["all"]))
                z = ph.contrast(np.asarray(row["arms_pm"][int(s == -1)]["all"]))
                S = round(float(np.angle(z / z0)) / credit["theta"])
            v = survey(graph, C, G, s, t, payee)
            w = 3 + 2 * t * S - v["early"] - v["late"] - F(v["J"])
            pairs.append(dict(t=t, S=S, work_besides_initial_cycle=str(w), **v))
        static = (
            F(pairs[0]["work_besides_initial_cycle"])
            - F(pairs[1]["work_besides_initial_cycle"])
        ) / 4
        assert static == s * target
        examples.append(dict(s=s, payee=payee, records=pairs, static=str(static)))
    return dict(target=str(target), sweep=list(SWEEP), examples=examples)


if __name__ == "__main__":
    result = collect()
    out = HERE / "phase_static.json"
    if not out.exists():
        out.write_text(json.dumps(result, indent=2) + "\n")
    assert same(result, json.loads(out.read_text()))
    for r in result["examples"]:
        print(
            r["s"],
            r["payee"],
            r["static"],
            [(u["S"], u["early"], u["late"], u["J"]) for u in r["records"]],
        )
