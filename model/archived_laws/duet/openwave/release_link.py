"""Read the returning single when a face rewrites its edge between displacements."""

from copy import deepcopy
import json
from math import cos, cosh, exp, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import WORK, Branch, event
from ..receipts import same
from . import current, return_link, split_release

RECEIPT = Path(__file__).with_suffix(".json")
G = law.BETA * law.GAMMA
ANGLE = 5 / 18
EDGE = (0, 4)


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)


def mark(start, i, tag):
    sim = deepcopy(start)
    j = 4 - i
    s = 1 if i == 0 else -1
    assert split_release.release(sim, i) == 3 * s
    assert split_release.send(sim, i, j)
    op = event(sim, EDGE, int(i == 0))
    peers = [k for k, pair in enumerate(sim.mesh.pair) if j in pair and i not in pair]
    assert sorted(sim.mesh.port[peers]) == [0, 1]
    assert all(np.all(sim.load[sim.mesh.pair[k]] == 1) for k in peers)
    row, answers = sim.compare(op, Branch([0, 0, 1, tag]))
    assert row["outcome"] == "odd" and row["port"] == 5
    assert row["before"]["electric"] == [0] and row["after"]["electric"] == [s]
    assert np.all(sim.reserve2 == 6) and sim.load[i] == 1 and sim.load[j] == 0
    assert answers[-1]["home"] == i and answers[-1]["analyser"] == "native"
    close(abs(np.vdot(sim.hands[i], law.basis(i)[:, tag])), 1)
    return sim, row["before"]


def path(sim, i, n, rewrite):
    j = 4 - i
    face = law.Opportunity("face", 0, sim.face_homes[0].index(j))
    assert int(sim.cycles[:, 0] @ sim.electric) == (-3 if i == 0 else 3)
    for _ in range(n - 3 + int(not rewrite)):
        row, _ = sim.compare(face, Branch([0, 1, 0, 0, 0]))
        assert row["outcome"] == "waiting"
    if rewrite:
        split_release.release(sim, j)
    assert split_release.send(sim, j, i) == rewrite
    assert sim.reserve2[i] == sim.reserve2[j] == 6 + int(rewrite)
    return event(sim, EDGE, int(j == 0)), face


def read(sim, op, j, shift=0.0):
    # Rephase just the returning single. Its block phase commutes with the turn.
    # A nonzero shift implements the counterfactual, never a native data point.
    out = []
    for work in range(3):
        trial = deepcopy(sim)
        trial.hands[4 - j, 3:] *= np.exp(1j * shift)
        row, r = trial.compare(op, Branch([0, 0, work]))
        assert row["outcome"] == "odd" and r[-1]["home"] == j
        assert r[-1]["kind"] == "phase" and r[-1]["analyser"] == "native"
        out.append(r[-2]["probabilities"][work] * np.array(r[-1]["probabilities"]))
    close(np.sum(out), 1)
    return np.array(out)


def finish(sim, op, face, j, rewrite):
    # After acceptance in {0,3}, postselection on the two further comparisons
    # has equal probability for both signs. Replay both on a common work label.
    factors = []
    for tag in (0, 3):
        end = deepcopy(sim)
        row, _ = end.compare(op, Branch([0, 0, 1, tag]))
        e = row["before"]["electric"][0]
        assert row["after"]["electric"][0] ** 2 - e**2 == (1 if rewrite else -1)
        checks = (face, event(end, EDGE, int(j > 0), "reserve") if rewrite else face)
        factor = 1
        for check, outcome in zip(
            checks,
            ("released", "transferred") if rewrite else ("stable", "stable"),
            strict=True,
        ):
            row, r = end.compare(check, Branch([0] * len(end.actors(check))))
            assert row["outcome"] == outcome
            factor *= np.prod([a["probabilities"][0] for a in r])
        factors.append(factor)
        assert end.reserve2[0] == end.reserve2[4] == 7
    close(*factors)
    return end.load.tolist(), end.reserve2.tolist(), end.electric.tolist()


def panel(marked, before, i, tag, n):
    j = 4 - i
    tables, ledgers = [], []
    for rewrite in (False, True):
        sim = deepcopy(marked)
        op, face = path(sim, i, n, rewrite)
        tables.append(read(sim, op, j))
        ledgers.append(finish(sim, op, face, j, rewrite))
        if not rewrite:
            deleted = read(sim, op, j, ANGLE)
            reverse = read(sim, op, j, 2 * ANGLE)
    assert ledgers[0] == ledgers[1]
    load, reserve2, electric = ledgers[0]
    assert [load[k] for k in EDGE] == before["load"]
    assert [reserve2[k] for k in EDGE] == before["reserve2"]
    assert [electric[op.index]] == before["electric"]
    for k in range(len(load)):
        if k not in EDGE:
            assert (load[k], reserve2[k]) == (marked.load[k], marked.reserve2[k])
    assert all(e == marked.electric[k] for k, e in enumerate(electric) if k != op.index)
    close(deleted, tables[1])
    tables.append(reverse)
    for t in tables[1:]:
        close(t[:, [1, 2, 4]], tables[0][:, [1, 2, 4]])
        close(t.sum(axis=1), tables[0].sum(axis=1))
    p = np.sum(tables, axis=1)
    kept = p[:, 0] + p[:, 3]
    signed = p[:, tag] - p[:, 3 - tag]
    u = law.pulse(5, -pi / 6)
    eta = sum(m[0, 0] * m[3, 3] for m in WORK)
    a = u[0, 0]
    b = u[3, 3] * np.exp((0.5 - 1j) * n * G)
    close(kept, (abs(a) ** 2 + abs(b) ** 2) / (1 + exp(n * G)))
    z = 2 * eta * a.conjugate() * b / (abs(a) ** 2 + abs(b) ** 2)
    close(signed / kept, [(z * np.exp(1j * t)).real for t in (-ANGLE, 0, ANGLE)])
    # On work 1 the two detection amplitudes coincide. Match even this reading.
    work = np.array(tables)[:, list(law.LEVELS).index(1)]
    fixed = (work[:, tag] - work[:, 3 - tag]) / (work[:, 0] + work[:, 3])
    close(fixed * eta, signed / kept)
    return np.r_[kept[0], signed, signed / kept, fixed]


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    starts = split_release.examples()
    funded = deepcopy(starts[0])
    split_release.release(funded, 0)
    assert split_release.send(funded, 0, 4)
    turns, _, ready, _ = current.frame()
    margin = return_link.tag_span(funded, 4, -1, turns, ready)
    close(G, (3 + sqrt(5)) / 32)
    rows = []
    for i, start in zip(EDGE, starts, strict=True):
        for tag in (0, 3):
            marked, before = mark(start, i, tag)
            rows.append([panel(marked, before, i, tag, n) for n in (3, 6, 9)])
    for row in rows[1:]:
        close(rows[0], row)
    table = np.array(rows[0])
    raw = table[:, 1:4]
    step = 3 * G
    x, y = raw[0] * cosh(step / 2), raw[1] * cosh(step)
    z = x + 1j * (y - x * cos(step)) / sin(step)
    angle = float(np.angle(z[0] / z[1]))
    close(angle, -ANGLE)
    close(abs(z), abs(z[1]))
    held = (z[1] * np.exp(1j * (angle - 2 * step))).real / cosh(1.5 * step)
    close(held, raw[2, 0])
    assert raw[2, 1] - held > 0.12
    return dict(
        mark_span_margin=margin,
        release_signs=[1, -1],
        native_marks=[0, 3],
        ready_counts=[3, 6, 9],
        columns=["refund", "rewrite_or_deleted", "reversed"],
        probability_0_or_3=table[:, 0].tolist(),
        score_before_followup=raw.tolist(),
        contrast_matched=table[:, 4:7].tolist(),
        contrast_matched_work_1=table[:, 7:].tolist(),
        inferred_angle=angle,
        held_refund_score=float(held),
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Release link receipt changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
