"""Unsteered reply sample and matched full instrument replays."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.quantum.instrument import Branch
from model.candidate_laws.duet.receipts import same
from ..face_signal.rates import settings
from . import echo

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220336
N = 32768
BATCH = 4096


def tables(sim):
    offers = settings()
    groups = [sim.actors(op) for op in offers]
    persons = np.array([list(g) + [20] * (5 - len(g)) for g in groups])
    source = np.full(1200, 20)
    dest = source.copy()
    for k, (op, g) in enumerate(zip(offers, groups, strict=True)):
        if op.kind == "reserve":
            source[k], dest[k] = g[op.choice], g[1 - op.choice]
    counts = np.array(
        [[g.index(a) if a in g else -1 for a in echo.ENDS] for g in groups]
    )
    assert np.all((counts >= 0).sum(axis=0) == 165)
    assert sum((source == 19) & (dest == 5)) == 2
    shared = (counts >= 0).all(axis=1)
    assert sum(shared) == 80 and sum(shared & (source == 20)) == 76
    return offers, persons, source, dest, counts


def replay(j, offers, history):
    answers = []
    for i in "AB":
        sim = echo.launch(i, j)
        q = [0, 0]
        ticks = [0, 0]
        neutral = [0, 0, 0]
        transfers = []
        for step, (k, mask) in enumerate(history, 1):
            op = offers[k]
            actors = sim.actors(op)
            r, a = sim.compare(
                op, Branch(tuple((mask >> u) & 1 for u in range(len(actors))))
            )
            for m, home in enumerate(echo.ENDS):
                if home in actors:
                    q[m] += 1
                    ticks[m] += int(a[actors.index(home)]["answer"] == "ready")
                    if a[actors.index(home)]["answer"] == "wait" and not set(
                        echo.ENDS
                    ).issubset(actors):
                        neutral[m] += 1
            if op.kind != "reserve" and set(echo.ENDS).issubset(actors):
                neutral[2] += 1
            if r["outcome"] == "transferred":
                transfers.append([actors[op.choice], actors[1 - op.choice]])
                local = bool(set(actors).intersection(echo.ENDS))
                assert local == (step == len(history))
        answers.append(
            dict(questions=q, ticks=ticks, neutral=neutral, transfers=transfers)
        )
    assert answers[0] == answers[1]
    return answers[0]


def batch(rng, j, sim, tab, trace):
    offers, persons, give, take, slot = tab
    p = echo.D * echo.Z ** np.arange(4)
    p = np.append(p, 1.0)
    h = np.zeros((BATCH, 21), int)
    h[:, :20] = sim.reserve2 - 6
    h[:, 20] = 4
    questions = np.zeros((BATCH, 2), int)
    ticks = questions.copy()
    neutral = np.zeros((BATCH, 3), int)
    hit = np.zeros(BATCH, bool)
    live = np.arange(BATCH)
    logs = []
    while len(live):
        ix = rng.integers(len(offers), size=len(live))
        selected = persons[ix]
        ready = rng.random(selected.shape) < p[h[live[:, None], selected]]
        if trace:
            logs.append((live, ix, (~ready) @ (1 << np.arange(5))))
        touched = slot[ix] >= 0
        questions[live] += touched
        yes = np.take_along_axis(ready, slot[ix], axis=1)
        ticks[live] += touched & yes
        both = touched.all(axis=1)
        neutral[live, :2] += touched & ~yes & ~both[:, None]
        neutral[live, 2] += both & (give[ix] == 20)
        a = give[ix]
        b = take[ix]
        paid = ready.all(axis=1) & (a != 20) & (h[live, a] > 0)
        h[live[paid], a[paid]] -= 1
        h[live[paid], b[paid]] += 1
        stop = paid & touched.any(axis=1)
        hit[live[stop]] = (a[stop] == 19) & (b[stop] == 5)
        live = live[~stop]
    assert h.min() >= 0 and np.all(h[:, :20].sum(axis=1) == 3)
    examples = []
    if trace:
        for value in (True, False):
            for index in np.flatnonzero(hit == value)[:2]:
                history = []
                for ids, ix, masks in logs:
                    r = int(np.searchsorted(ids, index))
                    if r == len(ids) or ids[r] != index:
                        break
                    history.append((int(ix[r]), int(masks[r])))
                record = replay(j, offers, history)
                assert record["questions"] == questions[index].tolist()
                assert record["ticks"] == ticks[index].tolist()
                assert record["neutral"] == neutral[index].tolist()
                assert (record["transfers"][-1] == [19, 5]) == value
                examples.append(dict(index=int(index), reply=value, **record))
    return questions[hit], ticks[hit], examples, neutral[hit]


def estimate(a):
    return dict(
        mean=a.mean(axis=0).tolist(),
        se=(a.std(axis=0, ddof=1) / np.sqrt(len(a))).tolist(),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = {}
    rng = np.random.Generator(np.random.Philox(SEED))
    tab = tables(echo.launch("A", "A"))
    for j in "AB":
        sim = echo.launch("A", j)
        assert N % BATCH == 0
        rows = [batch(rng, j, sim, tab, k == 0) for k in range(N // BATCH)]
        q = np.concatenate([r[0] for r in rows])
        ticks = np.concatenate([r[1] for r in rows])
        words = np.concatenate([r[3] for r in rows])
        counts = words.sum(axis=0)
        weights = np.array([85 * (1 - echo.D), 85 * (1 - echo.D * echo.Z), 76])
        pred = weights / weights.sum()
        n = counts.sum()
        chi = float(np.sum((counts - n * pred) ** 2 / (n * pred)))
        result[j] = dict(
            neutral=counts.tolist(),
            predicted=(n * pred).tolist(),
            chi2=chi,
            replies=len(q),
            misses=N - len(q),
            questions=estimate(q),
            ticks=estimate(ticks),
            difference=estimate(ticks[:, 0] - ticks[:, 1]),
            replays=rows[0][2],
        )
    return dict(seed=SEED, attempts_each=N, arms=result)


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    for j, row in data["arms"].items():
        print(j, {k: v for k, v in row.items() if k != "replays"})
