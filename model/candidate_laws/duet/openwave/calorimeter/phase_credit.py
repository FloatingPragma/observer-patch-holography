"""Carrier credits from two terminal quadratures, with an intervening face."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop, return_calibration
from model.candidate_laws.duet.openwave.settled import phase as ph
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
PAIRS = ((8, 3), (3, 2), (2, 1))
LAUNCH = np.stack([ph.vector(law.basis(i)[:, 0]) for i in (0, 1)])


def chance(reads, bits):
    return float(np.prod([a["probabilities"][b] for a, b in zip(reads, bits)]))


def normalize(rows):
    assert np.max(abs(rows.imag)) < 1e-11
    size = rows.real.sum(axis=1)
    assert min(size) > 0 and abs(size[1] - size[0]) < 1e-11
    return rows.real / size[:, None], float(size[0])


def first_stop(sim, op):
    """Native tag probabilities weighted by immediate approval on 2 to 1."""
    result = np.zeros(5)
    for w in range(3):
        r, answers = deepcopy(sim).compare(op, Branch((0, 0, w)))
        assert r["outcome"] == "strict" and answers[4]["home"] == 1
        assert answers[4]["analyser"] == "native"
        result += chance(answers, (0, 0, w)) * np.asarray(answers[4]["probabilities"])
    return result


def first_map(sim, op):
    x, a = [], []
    for v in ph.test_vectors():
        sim.hands[2] = v
        x.append(ph.vector(v))
        a.append(first_stop(sim, op))
    return np.linalg.solve(x, a)


def face_factor(sim, op, ground):
    """Sum all 32 native answer words and resum through first approval.

    Home 3 is discarded after this face. Its two possible scores remain
    fixed through all the trials, so mix the two entire retry maps.
    """
    total = np.zeros(25, complex)
    for level, weight in ((0, ground), (4, 1 - ground)):
        failed = np.zeros(25, complex)
        for bits in product((0, 1), repeat=5):
            cur = deepcopy(sim)
            cur.hands[2] = np.ones(5) / np.sqrt(5)
            cur.hands[3] = ph.IDENTITY[level]
            rec, answers = cur.compare(op, Branch(bits))
            # Diagonal filter. A uniform input has every matrix entry 1/5.
            row = 5 * chance(answers, bits) * ph.vector(cur.hands[2])
            if any(bits):
                assert rec["outcome"] == "waiting"
                failed += row
            else:
                success = row
        total += weight * success / (1 - failed)
    assert np.max(abs(total.reshape(5, 5).diagonal() - 1)) < 1e-11
    return total


def prefix(graph, s, t):
    if s:
        sim, _ = ph.prepare(graph, s, t)
    else:
        load = np.ones(20, int)
        load[8] += t
        load[1] -= t
        sim = law.ExponentialRepair(load, *graph)
        sim.hands[:] = ph.IDENTITY[4]
        sim.hands[8] = law.basis(0)[:, 0]
        for pair in ((2, 3), (3, 4)):
            rec, _ = sim.compare(event(sim, pair, 0, "reserve"), Branch((0, 0)))
            assert rec["outcome"] == "transferred"
    op = event(sim, (3, 8), 0, "reserve")
    rows = LAUNCH @ ph.tomography(sim, op, 8, 3, False)
    rec, _ = sim.compare(op, Branch((0, 0)))
    start = rec["after"]["reserve2"][1]
    assert start == 39
    for i, j in PAIRS[:2]:
        op = loop.move(sim, i, j, t)
        rows = rows @ ph.tomography(sim, op, i, j, False)
        rec, answers = sim.compare(op, Branch((0, 0, 2, 4)))
        assert rec["outcome"] == "odd" and answers[-1]["home"] == i
    # All work filters on 3's outgoing upper hand are scalar. Its
    # phase-0 and phase-3 rays each have ground probability one half.
    p = answers[-1]["probabilities"]
    assert abs(p[0] + p[3] + p[4] - 1) < 1e-12
    ground = (p[0] + p[3]) / 2
    return sim, rows, ground


def panel(sim, rows, ground, t, payee):
    sim = deepcopy(sim)
    op = law.Opportunity("face", 0, payee)
    rows = rows * face_factor(sim, op, ground)
    face, _ = sim.compare(op, Branch((0,) * 5))
    op = loop.move(sim, 2, 1, t)
    p, mass = normalize(rows @ ph.tomography(sim, op, 2, 1, True))
    assert abs(mass - 1) < 1e-11
    first, rate = normalize(rows @ first_map(sim, op))
    last, _ = sim.compare(op, Branch((0, 0)))
    assert last["outcome"] == "strict"
    endpoint = 39 - last["after"]["reserve2"][0]
    credit = face["after"]["reserve2"][2] - face["before"]["reserve2"][2]
    return dict(
        endpoint=endpoint,
        credit=credit,
        released=face["outcome"] == "released",
        all=p.tolist(),
        first=first.tolist(),
        first_rate=rate,
    )


def matched(graph, s, t):
    """Exact positive branch with the same carrier-ready counts 2,1,2.

    The blank has no writer and uses a refusal at 1 in place of the face.
    Both retain tag 4 on the odd singles only for this branch control.
    """
    out = []
    for setting in (0, 1):
        if s:
            sim, _ = ph.prepare(graph, s, t)
        else:
            load = np.ones(20, int)
            load[8] += t
            load[1] -= t
            sim = law.ExponentialRepair(load, *graph)
            sim.hands[:] = ph.IDENTITY[4]
        sim.hands[8] = law.basis(setting)[:, 0]
        ack = event(sim, (3, 8), 0, "reserve")
        rec, a = sim.compare(ack, Branch((0, 0)))
        assert rec["outcome"] == "transferred"
        mass = chance(a, (0, 0))
        for i, j in PAIRS[:2]:
            op = loop.move(sim, i, j, t)
            _, a = sim.compare(op, Branch((0, 0, 2, 4)))
            mass *= chance(a, (0, 0)) * a[-1]["probabilities"][4]
        op = loop.move(sim, 2, 1, t)
        if s:
            _, a = sim.compare(law.Opportunity("face", 0, 2), Branch((0,) * 5))
            mass *= chance(a, (0,) * 5)
        else:
            r, a = sim.compare(op, Branch((1, 0)))
            assert r["outcome"] == "waiting" and a[1]["home"] == 2
            mass *= chance(a, (1, 0))
        out.append(mass * first_stop(sim, op))
    p, accepted = normalize(np.stack(out))
    return dict(s=s, t=t, accepted=accepted, conditional=p.tolist())


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    theta = return_calibration.verify()["angle"]
    matches = []
    trials = []
    for t in (1, -1):
        blank = matched(graph, 0, t)
        matches.append(blank)
        prefixes = {s: prefix(graph, s, t) for s in (1, -1, 0)}
        np.testing.assert_allclose(prefixes[0][1], prefixes[1][1], atol=1e-11, rtol=0)
        np.testing.assert_allclose(prefixes[0][1], prefixes[-1][1], atol=1e-11, rtol=0)
        for s in (1, -1):
            trial = matched(graph, s, t)
            r = ph.contrast(np.array(trial["conditional"])) / ph.contrast(
                np.array(blank["conditional"])
            )
            inferred = round(float(np.angle(r)) / theta)
            assert abs(r - np.exp(1j * theta * inferred)) < 1e-11
            trial.update(
                inferred=inferred,
                visibility=abs(ph.contrast(np.array(trial["conditional"]))),
            )
            matches.append(trial)
        for payee in (4, 2, 1):
            arms = [panel(*prefixes[s], t, payee) for s in (1, -1)]
            reference = panel(*prefixes[0], t, payee)
            assert reference["endpoint"] == 1 and not reference["released"]
            metrics = {}
            for choice in ("first", "all"):
                z = [ph.contrast(np.array(a[choice])) for a in arms]
                z0 = ph.contrast(np.array(reference[choice]))
                ratio = z[0] / z[1]
                angle = float(np.angle(ratio))
                assert round(angle / theta) == 1
                if choice == "first" or payee == 4:
                    assert abs(ratio - np.exp(1j * theta)) < 1e-11
                angles = [float(np.angle(c / z0)) for c in z]
                decoded = [round(value / theta) for value in angles]
                for c, sign in zip(z, decoded, strict=True):
                    if choice == "first" or payee == 4:
                        assert abs(c / z0 - np.exp(1j * theta * sign)) < 1e-11
                    assert abs(np.angle(c / z0) - theta * sign) < 0.027
                assert min(map(abs, z + [z0])) > 0.0389
                metrics[choice] = dict(
                    angle=angle,
                    angles_to_blank=angles,
                    decoded=decoded,
                    visibility=list(map(abs, z + [z0])),
                )
            for s, arm in zip((1, -1), arms, strict=True):
                # Independent phase decoder. No price or release label is
                # used until the sign has been decoded by both procedures.
                item = next(x for x in matches if (x["s"], x["t"]) == (s, t))
                k = 0 if s == 1 else 1
                sign = metrics["all"]["decoded"][k]
                assert sign == metrics["first"]["decoded"][k] == item["inferred"]
                credit = 1 + 2 * t * sign - arm["endpoint"]
                assert credit == arm["credit"] and sign == (0 if s == t else s)
                assert arm["released"] == (s == t)
                arm.update(predicted_credit=credit)
            if payee == 2:
                assert [a["endpoint"] for a in arms] == [-1, -1]
            trials.append(
                dict(
                    t=t, payee=payee, arms_pm=arms, reference=reference, metrics=metrics
                )
            )
    return dict(theta=theta, matches=matches, trials=trials)


if __name__ == "__main__":
    result = collect()
    if not OUT.exists():
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    assert same(result, json.loads(OUT.read_text()))
    for x in result["matches"]:
        print(x["t"], x["s"], x["accepted"], x.get("inferred"), x.get("visibility"))
    for x in result["trials"]:
        print(x["t"], x["payee"], [a["endpoint"] for a in x["arms_pm"]], x["metrics"])
