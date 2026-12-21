"""Positive cost-eight histories from the same e4 opening as late.py."""

from itertools import pairwise
import json
from math import log10, prod
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import late, settlement, start

OUT = Path(__file__).with_suffix(".json")
ROUTES = (
    (1, 2, 3),
    (5, 19, 14, 13),
    (19, 9, 18),
    (6, 16, 7, 17, 8),
    (6, 0, 4),
    (15, 10),
    (15, 10),
)
READ = (3, 9, 4, 11, 5, 0)


def witness(s, t):
    sim = start.opening(s, t)
    clocks = [0] * 20
    records = []
    chance = 1.0

    def take(op, want):
        nonlocal chance
        homes = sim.actors(op)
        count = {"strict": 2, "odd": 1}.get(want, 0)
        branch = (0,) * len(homes) + (2,) * count + (4,) * count
        rec, replies = sim.compare(op, Branch(branch))
        assert rec["outcome"] == want
        assert max(abs(start.contrasts(sim))) <= 2
        chance *= law.OFFER_WEIGHTS[("load", "face", "reserve").index(op.kind)] / 60
        chance *= prod(
            a["probabilities"][k] for a, k in zip(replies, branch, strict=True)
        )
        for h in homes:
            clocks[h] += 1
        assert all(r["answer"] == "ready" for r in replies[: len(homes)])
        return rec, replies, [homes[0], clocks[homes[0]]]

    def ask(a, b, want, sign=0):
        if want == "transferred":
            bit = int(a > b)
            kind = "reserve"
        else:
            bit = 0 if want == "strict" else int((a < b) == (sign < 0))
            kind = "load"
        op = event(sim, tuple(sorted((a, b))), bit, kind)
        rec, ans, key = take(op, want)
        if kind == "load":
            assert rec["before"]["electric"] == [0]
            assert abs(rec["after"]["electric"][0]) == 1
        records.append(
            dict(
                event=key,
                pair=list(sim.actors(op)),
                setting=bit,
                outcome=want,
                answers=[a["answer"] for a in ans],
                prices2=rec["after"]["reserve2"],
            )
        )

    ask(6, 15, "strict")
    for path in ROUTES:
        for a, b in pairwise(path):
            ask(a, b, "transferred")
    assert sim.reserve2[0] == 10 and sim.reserve2[10] == 8
    assert np.all(sim.reserve2[[4, 3, 8, 18, 13, 14]] == 7)
    for path, sign in (((0, 4, 3, 8, 18), s), ((10, 14, 13), -s)):
        for a, b in pairwise(path):
            ask(a, b, "odd", sign)
    assert (sim.reserve2 == 6).all() and max(abs(sim.load - 1)) == 1
    ask(13, 18, "strict")
    assert (sim.load == 1).all() and sim.electric @ sim.electric == 8
    assert sim.reserve2.tolist() == [6 + int(i in (13, 18)) for i in range(20)]
    sim.check()
    sim.budget_check()
    edges = [
        [a, b, int(x)]
        for (a, b), x in zip(sim.mesh.pair.tolist(), sim.electric, strict=True)
        if x
    ]
    at_seal = log10(chance)
    marks = {str(h): clocks[h] for h in late.FACES}
    reports = {str(h): [] for h in late.FACES}
    assert set(READ) == late.WANTED
    previous = {13, 18}
    overlaps = []
    for f in READ:
        op = law.Opportunity("face", f, 0)
        now = set(sim.actors(op))
        overlaps.append(sorted(previous & now))
        assert overlaps[-1]
        previous = now
        rec, ans, key = take(op, "stable")
        assert rec["before"] == rec["after"]
        incoming = rec["before"]["electric"]
        c = sim.cycles[sim.face_edges[f], f].tolist()
        d = sum(x * y for x, y in zip(c, incoming, strict=True))
        assert d == {11: -s, 5: -t, 9: s, 4: t, 0: 2 * s, 3: -2 * s}[f]
        for h, faces in late.FACES.items():
            if f not in faces:
                continue
            i = sim.actors(op).index(h)
            reports[str(h)].append(
                dict(
                    event=key,
                    face=f,
                    question=clocks[h],
                    tick=clocks[h],
                    answer=ans[i]["answer"],
                    outcome=rec["outcome"],
                    electric=incoming,
                    orientation=c,
                    contrast=d,
                )
            )
    products = {str(h): late.read(reports[str(h)], h) for h in (6, 15)}
    assert [r["question"] for r in reports["11"]] == [1, 2]
    assert all(p == s * t for p in products.values())
    assert 0 < chance < 1
    return dict(
        s=s,
        t=t,
        contacts=records,
        seal_clocks=marks,
        edges=edges,
        prices2=sim.reserve2.tolist(),
        overlaps=overlaps,
        reports=reports,
        products=products,
        log10_through_seal=at_seal,
        log10_with_reports=log10(chance),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = json.loads(settlement.OUT.read_text())["terminals_for_both_starts"]
    rows = [witness(s, t) for s, t in late.SIGNS]
    # Compare after reading, using neither prices nor signs in the product rule.
    assert sorted((x["s"], x["t"], x["edges"]) for x in rows) == sorted(
        (x["s"], x["t"], x["edges"]) for x in data if x["cost"] == 8
    )
    assert all(x["prices2"] == rows[0]["prices2"] for x in rows)
    return dict(panels=rows)


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    print([r["products"] for r in verify()["panels"]])
