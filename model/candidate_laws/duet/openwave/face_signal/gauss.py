"""Dual-cell Gauss test from the signed receipts of a releasing pentagon."""

from copy import deepcopy
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import meter
from model.candidate_laws.duet.quantum.instrument import Branch
from model.candidate_laws.duet.receipts import same
from . import mirror, rates, trigger

OUT = Path(__file__).with_suffix(".json")


def clocks(sim, c):
    """Three questions at 15 within one unfinished history. All payees."""
    t = deepcopy(sim)
    f = 9
    homes = t.face_homes[f]
    indices = t.face_edges[f]
    assert homes == (5, 10, 14, 15, 19)
    rows = []
    for payee in range(5):
        t = deepcopy(sim)
        tags, receipts = [], []
        probability = 1.0
        for status, answer in (("waiting", 1), ("released", 0), ("stable", 0)):
            rec, replies = t.compare(
                law.Opportunity("face", f, payee), Branch((answer, 0, 0, 0, 0))
            )
            assert rec["outcome"] == status
            assert replies[homes.index(15)]["answer"] == "ready"
            probability *= (5 / 1200) * prod(
                r["probabilities"][int(r["answer"] == "wait")] for r in replies
            )
            # Only a common five-edge record goes into this detector.
            tags.append(int(c[indices] @ rec["before"]["electric"]))
            receipts.append(rec)
            assert max(abs(t.cycles.T @ t.electric)) == 3
        assert (
            abs(tags[0]) == 3
            and tags[1] == tags[0]
            and tags[2] == tags[0] - 5 * np.sign(tags[0])
        )
        assert probability > 0
        assert np.array_equal(
            receipts[1]["after"]["electric"], receipts[2]["before"]["electric"]
        )
        end, _ = t.compare(law.Opportunity("face", 5, 0), Branch((0,) * 5))
        assert end["outcome"] == "released" and max(abs(t.cycles.T @ t.electric)) <= 2
        rows.append(
            dict(
                payee=homes[payee],
                readings=tags,
                probability=float(probability),
                before=receipts[1]["before"]["electric"],
                after=receipts[2]["before"]["electric"],
            )
        )
    return rows


def panel(arm, sign, D, C, PT, PL):
    if arm in trigger.FACES:
        sim, _ = trigger.prepare(sign, arm)
        word = trigger.FACES[arm]
    else:
        sim, _ = mirror.prepare(sign, arm)
        word = mirror.ORDERS[arm]
    assert np.array_equal(sim.divergence, D)
    initial = sim.electric.copy()
    rows = []
    local = []
    for f in (*word, None):
        e = sim.electric.copy()
        np.testing.assert_array_equal(PT @ e, PT @ initial)
        assert (D @ e == sim.load - sim.initial).all()
        assert int(e @ PT @ e) == 128
        rho = C.T @ e
        longitudinal = int(e @ PL @ e)
        assert longitudinal + 128 == 120 * (e @ e)
        if f is None:
            assert max(abs(rho)) <= 2
            break
        assert np.flatnonzero(abs(rho) > 2).tolist() == [f]
        if arm == "A" and f == 9:
            local = clocks(sim, C[:, f])
        amount = int(abs(rho[f]) * 2 - 5)
        before = int(sim.reserve2.sum())
        rec, _ = sim.compare(law.Opportunity("face", f, 0), Branch((0,) * 5))
        assert rec["outcome"] == "released"
        assert int(sim.reserve2.sum()) - before == 2 * amount
        increment = sim.electric - e
        s = int(np.sign(rho[f]))
        np.testing.assert_array_equal(increment, -s * C[:, f])
        shift = C.T @ increment
        assert (
            shift[f] == -5 * s
            and sorted((s * shift).tolist()) == [-5] + [0] * 6 + [1] * 5
        )
        assert int(increment @ increment) == 5
        assert longitudinal - int(sim.electric @ PL @ sim.electric) == 120 * amount
        rows.append(
            dict(
                face=f,
                charge=int(rho[f]),
                change=shift.tolist(),
                longitudinal_times120=longitudinal,
                credit=amount,
            )
        )
    return dict(
        arm=arm,
        sign=sign,
        receipts=rows,
        terminal_times120=longitudinal,
        transverse_times120=int(e @ PT @ e),
        observer15=local,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    D, C, A, G, K, weights = meter.operators()
    assert weights == [25, 6, 1]
    # The oriented cycles from the separate work calibration.
    raw = law.graph()[2]
    orientation = np.diag(raw.T @ C) // 5
    np.testing.assert_array_equal(C, raw * orientation)
    assert not (D @ C).any()
    eye = np.eye(30, dtype=int)
    PT = 2 * D.T @ G @ D
    PL = C @ K @ C.T
    assert np.array_equal(PT + PL, 120 * eye)
    for P, rank in ((PT, 19), (PL, 11)):
        assert np.array_equal(P, P.T)
        assert np.array_equal(P @ P, 120 * P) and np.trace(P) == 120 * rank
    assert not (PL @ D.T).any() and not (PT @ C).any()
    # A magnetic increment can move all five edge entries. It has zero
    # signed sum there. Single seam current is a nonzero-charge control.
    i = np.flatnonzero(C[:, 9])
    u = 2 ** np.arange(20)
    vacuum = D.T @ u
    assert (vacuum[i] != 0).all() and (C.T @ vacuum == 0).all()
    assert abs(C[:, 9] @ (vacuum - eye[i[0]])) == 1
    panels = [
        panel(a, s, D, C, PT, PL) for a in ("L", "R", "A", "B", "C") for s in (1, -1)
    ]
    # Ask again before the last face settles the run.
    ratio = 1 / (1 + rates.D**5)
    return dict(
        orientation=orientation.tolist(),
        reread_lower=ratio,
        magnetic_example=vacuum[i].tolist(),
        panels=panels,
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    print(result["reread_lower"], result["panels"][4]["observer15"][0])
