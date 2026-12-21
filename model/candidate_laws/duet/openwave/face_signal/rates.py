"""Prediction from release weights on the all-upper five-face preparation."""

import json
from math import exp, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same
from . import trail

OUT = Path(__file__).with_suffix(".json")
D = exp(-law.BETA * (3 - law.GAMMA))
R = exp(-law.BETA / 2)
FACE = 25
HOME = 165
SHARED = 80


def settings():
    """Integer weights in 1/1200 from the public lottery."""
    table = []
    for kind, n, choices, w in zip(
        ("load", "face", "reserve"),
        (30, 12, 30),
        (2, 5, 2),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        weight = round(w * 1200 / n / choices)
        assert abs(weight * n * choices - w * 1200) < 1e-12
        for i in range(n):
            for b in range(choices):
                table.extend([law.Opportunity(kind, i, b)] * weight)
    assert len(table) == 1200
    return table


def stages(sim):
    """Show which attribute of the first question at face 5 separates the stages."""
    from copy import deepcopy

    trial = deepcopy(sim)
    path = []
    for k, j in enumerate(trail.FACES):
        m = trial.electric @ trial.cycles
        assert np.flatnonzero(abs(m) > 2).tolist() == [j] and abs(m[j]) == 3
        if k < 4:
            assert not set(trial.face_homes[j]).intersection((0, 6))
        path.append(int(abs(m[5])))
        rec = trial.apply(law.Opportunity("face", j, 0))
        assert rec["outcome"] == "released"
    assert path == [1, 1, 1, 2, 3]
    assert max(abs(trial.electric @ trial.cycles)) <= 2
    return path


def no_reserve(sim):
    """Stop before the first successful ordinary transfer. Keep all face payees."""
    edges = sim.mesh.pair
    oriented = np.concatenate([edges, edges[:, ::-1]])
    donor, recipient = oriented.T
    clean = np.zeros(6)
    early = np.zeros(5)
    first = np.zeros(5)

    # Sum each prefix, integrating all quiet and unsuccessful settings. The
    # two masses track no transfer, and no transfer AND no face-5 question.
    def advance(k, h, mass, hidden):
        clean[k] += mass
        if k == 5:
            return
        f = trail.FACES[k]
        homes = list(sim.face_homes[f])
        assert h.sum() == 2 * (k + 1)
        ready = D * R**h
        fire = FACE * prod(ready[i] for i in homes)
        transfer = 2 * ((h[donor] > 0) * ready[donor] * ready[recipient]).sum()
        unpaid = mass * fire / (fire + transfer)
        early[k] += hidden * FACE / (transfer + FACE + (fire if k < 4 else 0))
        unseen = hidden * fire / (transfer + FACE + (fire if k < 4 else 0))
        if k == 4:
            first[:] += unseen / 5
        for i in homes:
            x = h.copy()
            x[i] += 2
            advance(k + 1, x, unpaid / 5, unseen / 5)

    advance(0, sim.reserve2 - 6, 1.0, 1.0)
    return dict(
        no_transfer=clean.tolist(),
        first_question_before_transfer=early.tolist(),
        first_release_at_first_question=float(first.sum()),
        last_release_pays_6=float(clean[-1] / 5),
    )


def bounds():
    # Each completed release adds two spare halves. Before stage i+1, i completed.
    top = D**5
    ranges = []
    for k in range(7):
        lo = [top * R ** (2 * (j + 1)) for j in range(k)]
        ranges.append([prod(p / (1 + p) for p in lo), (top / (1 + top)) ** k])
    assert all(a[0] > b[1] for a, b in zip(ranges, ranges[1:]))
    q = HOME / (FACE * top)
    slow = sum(R ** (-2 * (j + 1)) for j in range(5))
    fast = sum(R ** (2 * (j + 1)) for j in range(5))
    return dict(
        depth=ranges,
        first_pays=[ranges[4][0] * top * R**10, ranges[4][1] * top],
        mean_questions=[5 * q, slow * q],
        mean_ticks=[fast * q * D, slow * q * D],
        variance_ratio=1 - SHARED / HOME,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sim = trail.prepare()
    actors = [sim.actors(op) for op in settings()]
    assert all(sum(i in a for a in actors) == HOME for i in (0, 6))
    assert sum(0 in a and 6 in a for a in actors) == SHARED
    assert sum(a == sim.face_homes[5] for a in actors) == FACE
    assert all(stages(trail.prepare(s)) == [1, 1, 1, 2, 3] for s in (1, -1))
    return dict(bounds=bounds(), priced=no_reserve(sim))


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
    print(data)
