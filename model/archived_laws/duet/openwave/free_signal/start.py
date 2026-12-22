"""A shortest blank-seam trigger for two consecutive face releases.

The supply fixes five load settings, each repeated until both approve.
No hand result is discarded. prepare() is one positive representative.
The detector pair is untouched through the last strict comparison.
"""

from copy import deepcopy
from itertools import pairwise, product
import json
from math import log10, pi, prod
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
PATH = (0, 1, 5, 19, 14, 10)
LISTEN = (6, 15)
MARK = law.Opportunity("face", 4, 0)
FACES = (9, 5)


def opening(s, t):
    assert s in (-1, 1) and t in (-1, 1)
    a = np.ones(20, int)
    a[0], a[10], a[15], a[6] = 1 + s, 1 - s, 1 + t, 1 - t
    sim = law.ExponentialRepair(a, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[0] = 10
    sim.reserve2[[1, 5, 19, 14, 6, 15]] = 7
    sim.energy2 = sim.total()
    assert sim.energy2 == 138 and not sim.electric.any()
    sim.check()
    sim.budget_check()
    return sim


def proposals(sim, s):
    for a, b in pairwise(PATH):
        bit = 0 if b == 10 else int((a < b) == (s < 0))
        yield event(sim, tuple(sorted((a, b))), bit)


def calibrated_opening(s, t):
    """Supplied upper writer rays, chosen backwards through successful transfers.

    Every link is fresh. The strict upper sign, and each ready, wait or
    work operator on either upper hand, acts by a scalar. At ordered homes
    a<b the forward turn and swap take (x,y) to (U†y,Ux) up to phases.
    """
    sim = opening(s, t)
    for op in reversed(list(proposals(sim, s))):
        a, b = sim.actors(op)
        turn = law.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * pi / 6)
        u = turn[3:, 3:]
        np.testing.assert_allclose(u.conj().T @ u, np.eye(2), atol=1e-12, rtol=0)
        sim.hands[[a, b], 3:] = np.array(
            [u.conj().T @ sim.hands[b, 3:], u @ sim.hands[a, 3:]]
        )
    sim.hands /= np.linalg.norm(sim.hands, axis=1)[:, None]
    return sim


def contrasts(sim):
    return sim.cycles.T @ sim.electric


def write(sim, s, rng):
    """Repeat only on a refusal. Return every comparison, wait and reading."""
    history = []
    for k, op in enumerate(proposals(sim, s)):
        assert set(sim.actors(op)).isdisjoint(LISTEN)
        assert max(abs(contrasts(sim))) <= 2 and sim.electric @ sim.electric == k
        while True:
            rec, replies = sim.compare(op, rng)
            history.append((rec, replies))
            if rec["outcome"] != "waiting":
                break
            assert rec["before"] == rec["after"]
        assert rec["outcome"] == ("strict" if k == 4 else "odd")
    return history


def representative(retry=False, calibrated_rays=False):
    # Branch takes answer indices. Work index 2 means label 3.
    seq = []
    for n in (1, 1, 1, 1, 2):
        if retry:
            seq.extend((1, 0))
        seq.extend((0, 0))
        seq.extend([0 if retry else 2] * n)
        seq.extend([0 if retry and not calibrated_rays else 4] * n)
    return Branch(seq)


def prepare(s, t):
    """All upper rays at launch. No question at 6 or 15, even the marker."""
    sim = opening(s, t)
    write(sim, s, representative())
    np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, rtol=0, atol=1e-12)
    return sim


def calibrated(s, t):
    """Common post-strict rays of the calibrated preparation, before marker."""
    sim = calibrated_opening(s, t)
    write(sim, s, representative())
    np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, rtol=0, atol=1e-12)
    return sim


def calibration(s, t):
    """Check all refusal masks and accepted work/phase branches at each step."""
    sim = calibrated_opening(s, t)
    rays = {
        str(i): [[float(z.real), float(z.imag)] for z in sim.hands[i, 3:]] for i in PATH
    }
    rows = []
    for op in proposals(sim, s):
        a, b = sim.actors(op)
        psi = np.kron(sim.hands[a], sim.hands[b])
        branches, rec = pair_branches(sim, op)
        assert rec["before"]["electric"] == [0]
        n = 2 if rec["outcome"] == "strict" else 1
        sim.compare(op, Branch((0, 0) + (2,) * n + (4,) * n))
        target = np.kron(sim.hands[a], sim.hands[b])
        approved = refused = other = 0.0
        works = set()
        for key, matrix in branches.items():
            v = matrix @ psi
            p = float(np.vdot(v, v).real)
            if any(key[:2]):
                assert p > 0
                refused += p
                direction = psi
            elif key[-n:] == (4,) * n:
                assert p > 0
                approved += p
                works.add(key[2 : 2 + n])
                direction = target
            else:
                other += p
                continue
            assert np.linalg.norm(v - direction * np.vdot(direction, v)) < 1e-12
        assert len(works) == 3**n
        assert other < 1e-24 and abs(approved + refused - 1) < 1e-12
        rows.append(dict(pair=[a, b], approval=approved, work_combinations=len(works)))
    witness = calibrated_opening(s, t)
    hist = write(witness, s, representative(True, True))
    assert len(hist) == 10
    for x in (sim, witness, calibrated(s, t)):
        np.testing.assert_allclose(abs(x.hands[:, 4]), 1, rtol=0, atol=1e-12)
        assert check_launch(x, s, t) == check_launch(sim, s, t)
    return dict(initial_doublets=rays, steps=rows)


def short_walks(sim):
    """Concatenate the positive path, strict seam and reversed negative path.

    With no earlier release and no detector contact, the signed write
    is exactly this walk's oriented sum, even if the two signs alternate.
    Include repeated edges, every start and both directions, ignoring funding.
    """
    nb = [{} for _ in range(20)]
    for edge, (a, b) in enumerate(sim.mesh.pair.tolist()):
        nb[a][b] = -sim.cycles[edge]
        nb[b][a] = sim.cycles[edge]
    gram = sim.cycles.T @ sim.cycles
    paths = np.zeros((20, 1, 12), int)
    counts = []
    for n in range(1, 5):
        paths = np.stack(
            [np.concatenate([paths[b] + d for b, d in row.items()]) for row in nb]
        )
        words = paths.reshape(-1, 12)
        assert len(words) == 20 * 3**n
        sizes = [len(words)]
        for _ in range(2):
            i, f = np.where(abs(words) > 2)
            words = words[i] - np.sign(words[i, f])[:, None] * gram[f]
            sizes.append(len(words))
        assert sizes[-1] == 0
        counts.append(sizes)
    return counts


def check_launch(sim, s, t):
    assert np.flatnonzero(sim.reserve2 - 6).tolist() == [6, 10, 14, 15]
    assert sim.reserve2.max() == 7 and sim.electric @ sim.electric == 5
    assert np.flatnonzero(sim.load - 1).tolist() == [6, 15]
    assert sim.load[15] == 1 + t and sim.load[6] == 1 - t
    assert not sim.electric[np.isin(sim.mesh.pair, LISTEN).any(axis=1)].any()
    homes = set(sim.actors(MARK))
    assert set(LISTEN) <= homes and homes.intersection(PATH[-2:]) == {10}
    assert deepcopy(sim).apply(MARK)["outcome"] == "stable"
    marker = sim.snapshot(MARK)
    assert marker["electric"] == [0] * 5
    # Potential releases on the written edges, with no intervening load
    # change. Actual detector motion can alter or prevent either release.
    trial = deepcopy(sim)
    reports = []
    e = event(trial, LISTEN, 0).index
    for f, sign in zip(FACES, (s, -s), strict=True):
        d = contrasts(trial)
        assert np.flatnonzero(abs(d) > 2).tolist() == [f] and d[f] == 3 * sign
        assert trial.electric[e] == 0
        for i in range(5):
            alt = deepcopy(trial)
            op = law.Opportunity("face", f, i)
            rec = alt.apply(op)
            assert rec["outcome"] == "released"
            assert (
                alt.reserve2[alt.actors(op)[i]] == trial.reserve2[alt.actors(op)[i]] + 2
            )
            if i == 0:
                next_trial = alt
            else:
                assert np.array_equal(alt.electric, next_trial.electric)
        reports.append(
            dict(face=f, incoming=int(d[f]), homes=list(trial.face_homes[f]))
        )
        trial = next_trial
    assert max(abs(contrasts(trial))) <= 2 and trial.electric[e] == -s
    assert not set(trial.face_homes[5]).intersection(PATH[-2:])
    return dict(
        marker=marker,
        contrasts=contrasts(sim).tolist(),
        enabled_sequence=reports,
        conditional_final_edge=int(trial.electric[e]),
    )


def panel(s, t):
    sim = prepare(s, t)
    launch = check_launch(sim, s, t)
    words = []
    for retry in (False, True):
        x = opening(s, t)
        rng = representative(retry)
        history = write(x, s, rng)
        assert len(history) == 5 * (1 + int(retry))
        assert check_launch(x, s, t) == launch
        answers = [r for _, rs in history for r in rs]
        p = prod(
            r["probabilities"][k] for r, k in zip(answers, rng.indices, strict=True)
        )
        assert p > 0
        words.append(
            dict(
                log10_probability_given_supplied_settings=log10(p),
                contacts=[
                    dict(
                        pair=x.mesh.pair[rec["index"]].tolist(),
                        choice=rec["choice"],
                        outcome=rec["outcome"],
                        answers=[r["answer"] for r in rs],
                    )
                    for rec, rs in history
                ],
            )
        )
    return dict(
        s=s, t=t, representatives=words, calibration=calibration(s, t), **launch
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    return dict(
        path=list(PATH),
        shorter_walks_then_first_then_second=short_walks(opening(1, 1)),
        panels=[panel(s, t) for s, t in product((1, -1), repeat=2)],
    )


def verify():
    receipt = collect()
    assert same(receipt, json.loads(OUT.read_text()))
    return receipt


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
