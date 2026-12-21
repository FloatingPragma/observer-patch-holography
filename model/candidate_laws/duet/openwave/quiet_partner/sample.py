"""Unguided first departures with the native work and phase tag at 6.

Conditional launch excludes prior approved contacts touching 0 or 6.
Before it every participating site has a sharp readiness probability.
The first approved touch and the work and tag at launch therefore do
not reweight the earlier words. Sample those words with all failed
touches and 10–15 opportunities. At the stopping draw use the selected
launch, without counting that random placeholder as an earlier contact.

After release retain every question involving 6 and every 10–15 turn.
Other settings preserve all bills and the rays used by the exit detectors.
Every upper state has identical readiness at the same price. Approved
turns at 15 can thus change 6's tag without changing any survival rule.

The raw histograms cap n at 40. The optional face split includes
each question on face 4 from initial preparation through the exit,
regardless of approval. The ready count starts after launch and ends
with the departure itself. Grouped rows include overlapping all-n totals.
The signed histogram uses the first approved quiet 10–15 turn since
opening, including before launch. With no such turn the sign is zero.
Insufficient-reserve contacts at source 12 are not quiet turns.
"""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, WORK, event
from model.candidate_laws.duet.receipts import same

SEED = 202612220232
N = 65536
OUT = Path(__file__).with_suffix(".json")
PANELS = tuple(product((10, 12), (1, -1)))
COLUMNS = ["source", "sign", "n", "exit", "choice", "tag6", "count"]
BINS = ("1", "2", "3-4", "5-8", "9+", "all")
OTHER, ROTATE, HOLD, START, REFUND, STRICT = range(6)
UPPER = [0, 15]


def opening(source, s):
    load = np.ones(20, int)
    load[0] += s
    load[[1, 4, 15, source]] -= s
    sim = law.ExponentialRepair(load, *apparatus()[0])
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    launch = event(sim, (0, 6), int(s < 0))
    rays = []
    for w in range(3):
        released = deepcopy(sim)
        rec, _ = released.compare(launch, Branch((0, 0, w, 4)))
        assert rec["outcome"] == "odd" and np.all(released.reserve2 == 6)
        rays.append(released.hands[[0, 6]])
    np.testing.assert_allclose(
        abs(np.sum(rays * rays[0].conj(), axis=-1)), 1, atol=1e-12, rtol=0
    )
    return sim, launch, released


def lottery(sim, before):
    """Check the omitted settings. None changes the watched hands or bills."""
    ops, weights, slots, peers, codes, turns = [], [], [], [], [], []
    rates = [sim.readiness_amplitudes(sim.store_levels(h)) for h in range(20)]
    for (kind, size, bits), p in zip(
        (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)),
        law.OFFER_WEIGHTS,
        strict=True,
    ):
        for index, choice in product(range(size), range(bits)):
            op = law.Opportunity(kind, index, choice)
            actors = sim.actors(op)
            rec = deepcopy(sim).apply(op)
            outcome = rec["outcome"]
            code = OTHER
            if before and (6 in actors or 0 in actors):
                code = START
            elif rec["before"] != rec["after"]:
                assert not before
                if actors == (0, 6):
                    assert outcome == "odd"
                    code = REFUND
                else:
                    assert actors == (6, 15) and outcome == "strict"
                    code = STRICT
            elif outcome == "odd":
                assert not before and actors == (0, 6)
                code = HOLD
            elif outcome == "quiet" and set(actors).intersection((0, 6, 15)):
                assert actors == (10, 15)
                code = ROTATE
            if code == OTHER and 6 not in actors:
                continue
            angles = (2 * choice - 1) * np.pi / 6
            turns.append(
                law.pulse(int(sim.mesh.port[index]), angles)
                if kind == "load"
                else np.eye(5)
            )
            ops.append(op)
            weights.append(p / (size * bits))
            slots.append(actors.index(6) if 6 in actors else -1)
            peers.append(
                [rates[h][0][0 if before and h == 0 else 4] for h in actors]
                + [1] * (5 - len(actors))
            )
            codes.append(code)
    mat = np.array(turns)
    assert max(abs(mat[:, :3, 3:]).ravel()) < 1e-12
    assert all(abs(p[3] - p[4]) < 1e-12 for p, _ in rates)
    return (
        ops,
        np.array(weights) / sum(weights),
        np.array(slots),
        np.array(peers),
        np.array(codes),
        mat,
        rates[6],
    )


def draw(rng, p):
    np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-12, rtol=0)
    return np.sum(rng.random((len(p), 1)) >= np.cumsum(p, axis=1)[:, :-1], axis=1)


def detect(rng, v):
    """Receiving single's two native readings, including the work filter."""
    meter = np.stack([np.diag(k).real for k in WORK])
    pw = abs(v) ** 2 @ (meter**2).T
    w = draw(rng, pw)
    z = v * meter[w] / np.sqrt(pw[np.arange(len(w)), w, None])
    pt = abs(z @ law.basis(6).conj()) ** 2
    return w, draw(rng, pt), pw, pt


def rotate(u, v, adjoint):
    return np.einsum("nij,nj->ni", u.conj().transpose(0, 2, 1) if adjoint else u, v)


def stage(rng, sim, launch, before, upper, records, traces):
    ops, p, slots, peers, codes, turns, (ready, filt) = lottery(sim, before)
    face = np.array([op.kind == "face" and op.index == 4 for op in ops])
    choices = np.array([op.choice for op in ops])
    if not before:
        traveller = np.repeat(sim.hands[[6]], N, axis=0)
        upper[0] = sim.hands[0]
    active = np.arange(N)
    while len(active):
        k = rng.choice(len(p), size=len(active), p=p)
        pr = peers[k]
        touched = np.flatnonzero(slots[k] >= 0)
        rows = active[touched]
        col = slots[k[touched]]
        if not before:
            records[rows, 0] += 1
            pr[touched, col] = abs(traveller[rows]) ** 2 @ ready
        yes = rng.random(pr.shape) < pr
        if not before:
            records[rows, 7] += yes[touched, col]
            v = traveller[rows] * np.array(filt)[(~yes[touched, col]).astype(int)]
            traveller[rows] = v / np.linalg.norm(v, axis=1)[:, None]
        action = np.where(yes.all(axis=1), codes[k], OTHER)
        # The first approved touch is drawn from the selected launch
        # class instead. Its identity is independent of the prior words
        # since all readiness probabilities are constant until launch.
        records[active[face[k] & (action != START)], 4] = 1
        spins = np.flatnonzero(action == ROTATE)
        where = active[spins]
        upper[1, where] = rotate(turns[k[spins]], upper[1, where], True)
        first = spins[records[where, 8] == 0]
        records[active[first], 8] = 2 * choices[k[first]] - 1
        records[where, 5 if before else 6] += 1
        if not before:
            holds = np.flatnonzero(action == HOLD)
            where = active[holds]
            upper[0, where] = rotate(turns[k[holds]], upper[0, where], False)
            traveller[where] = rotate(turns[k[holds]], traveller[where], True)
            for ending in (REFUND, STRICT):
                done = np.flatnonzero(action == ending)
                if not len(done):
                    continue
                where = active[done]
                strict = ending == STRICT
                # One triplet and one upper hand stay in separate blocks.
                # Strict sign acts trivially, refund link only by a scalar.
                # The unobserved peer's detector outcomes sum to one.
                v = rotate(turns[k[done]], upper[int(strict), where], strict)
                work, tag, pw, pt = detect(rng, v)
                records[where, 1] = int(strict)
                records[where, 2] = choices[k[done]]
                records[where, 3] = tag
                for j in np.flatnonzero(where < len(traces)):
                    traces[where[j]].append(
                        (
                            ops[k[done[j]]],
                            pr[done[j]].copy(),
                            work[j],
                            tag[j],
                            pw[j],
                            pt[j],
                        )
                    )
        for i in np.flatnonzero((active < len(traces)) & (action < REFUND)):
            if action[i] == START:
                traces[active[i]].append((launch, None, (0, 0, 0, 4)))
            else:
                traces[active[i]].append(
                    (ops[k[i]], pr[i].copy(), (~yes[i]).astype(int))
                )
        active = active[action < START]


def audit(sim, trace, record):
    """Replay the retained stream through the full five-level instrument."""
    trial = deepcopy(sim)
    data = np.zeros(9, int)
    started = False
    for item in trace:
        op, pr = item[:2]
        actors = trial.actors(op)
        if started and 6 in actors:
            data[0] += 1
        if op.kind == "face" and op.index == 4:
            data[4] = 1
        if len(item) == 6:
            _, _, w, t, pw, pt = item
            strict = actors == (6, 15)
            branch = (0, 0, w, 2, t) if strict else (0, 0, w, t)
            rec, answers = trial.compare(op, Branch(branch))
            data[1:4] = (int(rec["outcome"] == "strict"), op.choice, t)
            assert rec["before"] != rec["after"]
            for kind, v in (("work", pw), ("phase", pt)):
                ans = next(a for a in answers if a["home"] == 6 and a["kind"] == kind)
                np.testing.assert_allclose(v, ans["probabilities"], atol=1e-12, rtol=0)
        else:
            rec, answers = trial.compare(
                op, Branch(item[2][: len(actors)] if pr is not None else item[2])
            )
            if pr is None:
                assert not started
                started = True
            elif rec["outcome"] == "quiet":
                assert actors == (10, 15)
                data[5 + int(started)] += 1
                if data[8] == 0:
                    data[8] = 2 * op.choice - 1
            elif not started:
                assert rec["outcome"] == "waiting"
        if pr is not None:
            if started and 6 in actors:
                data[7] += int(answers[actors.index(6)]["answer"] == "ready")
            np.testing.assert_allclose(
                pr[: len(actors)],
                [a["probabilities"][0] for a in answers[: len(actors)]],
                atol=1e-12,
                rtol=0,
            )
    np.testing.assert_array_equal(data, record)


def histogram(records):
    rows, counts = np.unique(records, axis=0, return_counts=True)
    return [
        [n, "strict" if outcome else "refund", bit, tag, *rest, count]
        for (n, outcome, bit, tag, *rest), count in zip(
            rows.tolist(), counts.tolist(), strict=True
        )
    ]


def panel(source, s, signed=None):
    rng = np.random.Generator(np.random.Philox([SEED, source, int(s < 0)]))
    sim, launch, released = opening(source, s)
    upper = np.repeat(sim.hands[UPPER, None, :], N, axis=1)
    records = np.zeros((N, 9), int)
    traces = [[] for _ in range(32)]
    stage(rng, sim, launch, True, upper, records, traces)
    stage(rng, released, launch, False, upper, records, traces)
    for trace, row in zip(traces, records[: len(traces)], strict=True):
        audit(sim, trace, row)
    assert np.all(records[:, 0] > 0)
    assert np.all(records[:, 1] | (records[:, 2] == int(s > 0)))
    assert set(records[:, 3]) == {0, 3, 4}
    assert (records[:, 5:7] > 0).any() == (source == 10)
    assert np.all((records[:, 7] >= 1) & (records[:, 7] <= records[:, 0]))
    raw = records[:, [0, 1, 2, 3, 4, 7]].copy()
    raw[:, 0] = np.minimum(raw[:, 0], 40)
    assert np.array_equal(records[:, 8] != 0, records[:, 5:7].sum(axis=1) > 0)
    if signed is not None:
        runs = histogram(np.column_stack([raw[:, :4], records[:, 8]]))
        signed.extend([[source, s, *row] for row in runs])
    grouped = raw[:, :4].copy()
    grouped[:, 0] = np.searchsorted([1, 2, 4, 8], grouped[:, 0])
    all_rows = grouped.copy()
    all_rows[:, 0] = 5
    bins = [[BINS[n], *rest] for n, *rest in histogram(np.vstack([grouped, all_rows]))]
    diagnostics = dict(
        source=source,
        sign=s,
        pre=int(records[:, 5].sum()),
        post=int(records[:, 6].sum()),
        pre_nonzero=int((records[:, 5] > 0).sum()),
        post_nonzero=int((records[:, 6] > 0).sum()),
        max_n=int(records[:, 0].max()),
        audited=len(traces),
    )
    return histogram(raw[:, :4]), bins, histogram(raw), diagnostics


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    results = dict(
        seed=SEED,
        per_panel=N,
        columns=COLUMNS,
        face_columns=COLUMNS[:-1] + ["face4", "ready6", "count"],
        signed_columns=COLUMNS[:-1] + ["first_quiet", "count"],
        rows=[],
        grouped=[],
        face=[],
        signed=[],
        diagnostics=[],
    )
    for source, s in PANELS:
        rows, grouped, face, diagnostic = panel(source, s, results["signed"])
        for key, values, total in (
            ("rows", rows, N),
            ("grouped", grouped, 2 * N),
            ("face", face, N),
        ):
            assert sum(row[-1] for row in values) == total
            results[key].extend([[source, s, *row] for row in values])
        results["diagnostics"].append(diagnostic)
    return results


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    elif sys.argv[1:]:
        raise SystemExit("Use --write to refresh the receipt.")
    else:
        result = verify()
    print(result["diagnostics"])
