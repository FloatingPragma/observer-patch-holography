"""Passive future records after two distinct blank openings with matched terminal prices."""

from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")


@cache
def graph():
    return law.graph()


def pairs(pad=False):
    """Yield opening1, opening2, word1, word2. Each opening gives vacancies then doubles."""
    mesh, d, _ = graph()
    neighbours = [set(np.flatnonzero(row < 0).tolist()) for row in d @ d.T]
    for u, v in mesh.pair.tolist():
        outer = sorted((neighbours[u] | neighbours[v]) - {u, v})

        def word(a, b):
            x, y = (u, v) if a in neighbours[u] else (v, u)
            if b in neighbours[y]:
                ops = [
                    ("strict", x, a),
                    ("strict", y, b),
                    ("reserve", a, x),
                    ("reserve", b, y),
                ]
            else:
                ops = [
                    ("strict", x, a),
                    ("reserve", a, x),
                    ("reserve", x, b),
                    ("odd", b, x),
                    ("strict", x, y),
                ]
            if pad:
                for z in outer:
                    if z not in (a, b):
                        dest = u if z in neighbours[u] else v
                        ops.extend([("reserve", z, dest)] * 2)
            return ops

        for m in combinations(outer, 2):
            p = tuple(i for i in outer if i not in m)
            yield ((u, v), m), (p, (u, v)), word(*m), word(*p)


def prepare(opening, word, probe=None, *, audit=None, probe_sign=-1):
    """Take both ready, work label 3 (index 2) and native phase tag 4 at new singles."""
    vacancies, doubles = opening
    loads = np.ones(20, int)
    loads[list(vacancies)] = 0
    loads[list(doubles)] = 2
    if probe is not None:
        home, reserve2 = probe
        assert all(home not in (a, b) for _, a, b in word)
        assert loads[home] == 1 and reserve2 >= law.MINIMUM2
        assert probe_sign in {-1, 1}
        loads[home] = 1 + probe_sign
    sim = law.ExponentialRepair(loads, *graph())
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(law.MINIMUM2)
    if probe is not None:
        sim.reserve2[home] = reserve2
    sim.energy2 = sim.total()
    chance = 1.0
    for kind, a, b in word:
        if kind == "reserve":
            bit = int(a > b)
            want = "transferred" if sim.reserve2[a] > law.MINIMUM2 else "empty_reserve"
        else:
            bit = int((a < b) == (sim.load[a] == 0)) if kind == "odd" else 0
            want = kind
        family = "reserve" if kind == "reserve" else "load"
        op = event(sim, tuple(sorted((a, b))), bit, family)
        readers = {"reserve": 0, "odd": 1, "strict": 2}[kind]
        key = (0, 0) + (2,) * readers + (4,) * readers
        rec, reports = sim.compare(op, Branch(key))
        assert rec["outcome"] == want
        assert all(r["answer"] == "ready" for r in reports[:2])
        assert [r["answer"] for r in reports[2:]] == [3] * readers + [4] * readers
        chance *= law.OFFER_WEIGHTS[2 if family == "reserve" else 0] / 60
        chance *= prod(r["probabilities"][k] for r, k in zip(reports, key, strict=True))
    assert chance > 0
    if audit is not None:
        audit.append(float(chance))
    return sim


def reduced(sim, op, keys):
    """One actual future call. Suppress only the individual edge reports."""
    row, answers = sim.compare(op, Branch(keys))
    for side in ("before", "after"):
        row[side] = row[side].copy()  # On a wait both snapshots share a dictionary.
        values = row[side].pop("electric")
        if op.kind == "face":
            c = sim.cycles[:, op.index]
            row[side]["contrast"] = int(c[np.flatnonzero(c)] @ values)
    for r in answers:
        del r["probabilities"]
    return row, answers


def future(x, y):
    """Native comparison through waits, a paid transfer and quiet turns on differing edges."""
    edges = np.flatnonzero(x.electric != y.electric)
    a, b = map(int, x.mesh.pair[edges[0]])
    offers = [(law.Opportunity("face", j, 0), (0, 0, 0, 0, j % 2)) for j in range(12)]
    donor = a if x.reserve2[a] > 6 else b
    assert x.reserve2[donor] > 6
    offers.append((event(x, (a, b), int(donor == b), "reserve"), (0, 0)))
    for k in edges.tolist():
        for bit in (0, 1):
            offers.append((law.Opportunity("load", k, bit), (0, 0)))
        offers.append((law.Opportunity("load", k, 0), (1, 0)))
    for op, keys in offers:
        assert reduced(x, op, keys) == reduced(y, op, keys)
        overlap = abs((x.hands.conj() * y.hands).sum(axis=1))
        np.testing.assert_allclose(overlap, 1, rtol=0, atol=2e-12)
    return len(offers)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    counts = Counter()
    probabilities = []
    examples = {}
    for a, b, u, v in pairs(pad=True):
        centre = a[0]
        assert centre == b[1]
        hits = Counter(tuple(sorted((i, j))) for _, i, j in u)
        assert hits == Counter(tuple(sorted((i, j))) for _, i, j in v)
        ticks = Counter(i for _, h, k in u for i in (h, k))
        goal = len(u) - 4
        assert len(ticks) == 6 and all(
            n == (goal if i in centre else 2) for i, n in ticks.items()
        )
        x = prepare(a, u, audit=probabilities)
        y = prepare(b, v, audit=probabilities)
        prices = np.full(20, 6)
        prices[list(centre)] = 12 - goal
        for sim in (x, y):
            assert (sim.load == 1).all() and np.array_equal(sim.reserve2, prices)
            np.testing.assert_allclose(abs(sim.hands[:, 4]), 1, atol=2e-12, rtol=0)
        f = x.cycles.T @ x.electric
        assert np.array_equal(f, y.cycles.T @ y.electric) and max(abs(f)) <= 2
        assert np.array_equal(
            x.electric - y.electric, x.divergence[list(centre)].sum(0)
        )
        k = "split" if goal == 4 else "same_side"
        counts[k] += 1
        if k not in examples:
            examples[k] = dict(
                openings=[[list(p), list(m)] for p, m in (a, b)],
                words=[list(map(list, word)) for word in (u, v)],
                padded_probabilities=probabilities[-2:],
                prices2=prices.tolist(),
                contrasts=f.tolist(),
                questions_and_ticks=[ticks[i] for i in range(20)],
                future_questions_checked=future(x, y),
            )
    assert counts == {"split": 120, "same_side": 60}
    return dict(
        classes=dict(counts),
        padded_words=len(probabilities),
        minimum_word_probability=min(probabilities),
        examples=examples,
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Passive comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
