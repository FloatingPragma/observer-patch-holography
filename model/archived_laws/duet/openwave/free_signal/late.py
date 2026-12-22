"""Duet from blank seams. No payoff, detector or trajectory filter.

The audit supplies a delivered archive cut at the first all-single
stable ledger. The same free stream then runs through fresh questions.
Absolute question and ready counts are on each participant's own tape.
"""

from collections import Counter
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same
from . import start

SEED = 202612220317
COUNT = 24
CHECK = (0, 2, 3, 5)
SIGNS = tuple(product((1, -1), repeat=2))
FACES = {1: (0, 5), 6: (11, 5), 11: (3, 4), 15: (9, 4)}
WANTED = set().union(*FACES.values())
OUT = Path(__file__).with_suffix(".json")


def delivered(sim):
    """Five previous-version neighbour unions deliver all sealed home prefixes."""
    neighbors = [[] for _ in range(20)]
    for a, b in sim.mesh.pair.tolist():
        neighbors[a].append(b)
        neighbors[b].append(a)
    journal = [1 << i for i in range(20)]
    for _ in range(5):
        journal = [
            journal[h] | journal[a] | journal[b] | journal[c]
            for h, (a, b, c) in enumerate(neighbors)
        ]
    assert set(journal) == {(1 << 20) - 1}
    return 5


def read(pair, home):
    """Use only the two local reports in the fixed face orientations."""
    assert pair[0]["question"] < pair[1]["question"]
    d = {r["face"]: r["contrast"] for r in pair}
    a, b = FACES[home]
    return d[a] * d[b]


class Fast:
    """Same draws. Use the native joint instrument on every possible load move.

    Absent a move, readiness is diagonal and a quiet or held load
    applies two independent rotations. Keep the full five-component rays.
    """

    def __init__(self, sim):
        self.settings = {}
        self.rotations = {}
        for kind, size, choices in (
            ("load", 30, 2),
            ("face", 12, 5),
            ("reserve", 30, 2),
        ):
            for i, j in product(range(size), range(choices)):
                op = law.Opportunity(kind, i, j)
                self.settings[kind, i, j] = (op, sim.actors(op))
                if kind == "load":
                    u = law.pulse(int(sim.mesh.port[i]), (2 * j - 1) * pi / 6)
                    self.rotations[i, j] = (u, u.conj().T)
        self.filters = {}
        for q in range(6, 25):
            self.filters[q] = sim.readiness_amplitudes(
                [(q - 2 * a, -b) for a, b in law.HAND_ENERGIES]
            )
        assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)

    def proposal(self, rng):
        x = rng.random()
        kind = "load" if x < 0.65 else "face" if x < 0.90 else "reserve"
        i = rng.integers(12 if kind == "face" else 30)
        j = rng.integers(5 if kind == "face" else 2)
        return self.settings[kind, i, j]

    def ask(self, sim, rng, op, homes, fresh):
        i, j = op.index, op.choice
        if op.kind == "load":
            a, b = homes
            diff = sim.load[b] - sim.load[a]
            result = "quiet"
            if diff:
                if abs(diff) == 2:
                    return sim.compare(op, rng)
                w = 1 + 2 * sim.electric[i] * (1 if diff > 0 else -1)
                if min(sim.reserve2[a], sim.reserve2[b]) < 6 + w:
                    result = "insufficient_reserve"
                elif (diff > 0) == bool(j):
                    return sim.compare(op, rng)
                else:
                    result = "odd"
        elif op.kind == "face":
            if fresh or abs(sim.electric @ sim.cycles[:, i]) > 2:
                return sim.compare(op, rng)
            result = "stable"
        else:
            a, b = homes[j], homes[1 - j]
            result = "transferred" if sim.reserve2[a] > 6 else "empty_reserve"

        replies = []
        joint = True
        for h in homes:
            ray = sim.hands[h]
            weights, filt = self.filters[sim.reserve2[h]]
            p = float(abs(ray) ** 2 @ weights)
            ready = rng.random() < p
            v = ray * filt[int(not ready)]
            sim.hands[h] = v / sqrt(float(np.vdot(v, v).real))
            replies.append(
                dict(kind="readiness", home=h, answer="ready" if ready else "wait")
            )
            joint &= ready
        if not joint:
            result = "waiting"
        elif result in ("quiet", "odd"):
            u, v = self.rotations[i, j]
            sim.hands[a] = u @ sim.hands[a]
            sim.hands[b] = v @ sim.hands[b]
        elif result == "transferred":
            sim.reserve2[a] -= 1
            sim.reserve2[b] += 1
        return dict(outcome=result), replies


def run(n, fast=True):
    s, t = SIGNS[n % 4]
    rng = np.random.default_rng([SEED, n])
    sim = start.opening(s, t)
    # Update the sealed prefix from the opening and agreed local changes.
    # Two questions writing the same seam share both endpoint orders.
    loads = sim.initial.copy()
    edges = np.zeros_like(sim.electric)
    engine = Fast(sim) if fast else None
    question = [0] * 20
    tick = [0] * 20
    outcomes = Counter()
    bills = Counter()
    receipts = []
    reports = {str(i): [] for i in FACES}
    pending = WANTED.copy()
    sealed = None

    def clocks():
        return {str(h): [question[h], tick[h]] for h in FACES}

    while pending:
        if fast:
            op, homes = engine.proposal(rng)
            rec, ans = engine.ask(sim, rng, op, homes, sealed is not None)
        else:
            op = law.proposal(rng, sim)
            rec, ans = sim.compare(op, rng)
            homes = sim.actors(op)
        for h, r in zip(homes, ans[: len(homes)], strict=True):
            assert r["kind"] == "readiness" and r["home"] == h
            question[h] += 1
            tick[h] += int(r["answer"] == "ready")
        event = [homes[0], question[homes[0]]]
        result = rec["outcome"]
        before, after = rec.get("before"), rec.get("after")
        if sealed is None:
            outcomes[result] += 1
            if (
                before
                and result in ("strict", "odd")
                and before["load"] != after["load"]
            ):
                assert loads[list(homes)].tolist() == before["load"]
                assert int(edges[op.index]) == before["electric"][0]
                loads[list(homes)] = after["load"]
                edges[op.index] = after["electric"][0]
                bill = after["electric"][0] ** 2 - before["electric"][0] ** 2
                released = 2 if result == "strict" else 0
                assert sum(after["reserve2"]) - sum(before["reserve2"]) == 2 * (
                    released - bill
                )
                bills[bill] += 1
                if released:
                    receipts.append(
                        dict(
                            event=event,
                            strict=list(homes),
                            choice=int(op.choice),
                            before=before,
                            after=after,
                            bill=bill,
                            answers=[r["answer"] for r in ans],
                        )
                    )
            if result == "released":
                ids = sim.face_edges[op.index]
                assert edges[ids].tolist() == before["electric"]
                edges[ids] = after["electric"]
                value = (sum(after["reserve2"]) - sum(before["reserve2"])) // 2
                assert value > 0
                receipts.append(
                    dict(
                        event=event,
                        face=int(op.index),
                        payee=homes[op.choice],
                        credit=value,
                    )
                )
            if outcomes["strict"] == 2 and max(abs(sim.cycles.T @ edges)) <= 2:
                assert (loads == 1).all()
                assert np.array_equal(loads, sim.load) and np.array_equal(
                    edges, sim.electric
                )
                sim.check()
                sim.budget_check()
                cost = int(edges @ edges)
                assert (
                    sum(k * v for k, v in bills.items())
                    - sum(r.get("credit", 0) for r in receipts)
                    == cost
                )
                assert int(sim.reserve2.sum() - 120) == 18 - 2 * cost
                sealed = dict(
                    clocks=clocks(),
                    outcomes=dict(sorted(outcomes.items())),
                    question_records=sum(question),
                    ready_records=sum(tick),
                    load_bills={str(k): v for k, v in sorted(bills.items())},
                    events=sorted(receipts, key=lambda r: r["event"]),
                    edges=[
                        [a, b, int(x)]
                        for (a, b), x in zip(sim.mesh.pair.tolist(), edges, strict=True)
                        if x
                    ],
                    seam_cost=cost,
                )
            continue

        assert result in ("quiet", "stable", "waiting", "transferred", "empty_reserve")
        if op.kind != "face" or op.index not in pending:
            continue
        f = int(op.index)
        pending.remove(f)
        c = sim.cycles[sim.face_edges[f], f].tolist()
        incoming = before["electric"]
        d = sum(x * y for x, y in zip(c, incoming, strict=True))
        assert abs(d) <= 2 and before == after
        for h, faces in FACES.items():
            if f not in faces:
                continue
            i = homes.index(h)
            assert sealed["clocks"][str(h)][0] < question[h]
            reports[str(h)].append(
                dict(
                    event=event,
                    face=f,
                    question=question[h],
                    tick=tick[h],
                    answer=ans[i]["answer"],
                    outcome=result,
                    electric=incoming,
                    orientation=c,
                    contrast=d,
                )
            )
    assert np.array_equal(edges, sim.electric)
    sim.check()
    sim.budget_check()
    for h in FACES:
        pair = reports[str(h)]
        assert len(pair) == 2 and set(r["face"] for r in pair) == set(FACES[h])
        assert pair[0]["question"] < pair[1]["question"]
    products = {str(h): read(reports[str(h)], h) for h in (6, 15)}
    assert all((x == 1) == (s == t) for x in products.values())
    return dict(n=n, s=s, t=t, seal=sealed, reports=reports, products=products)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    runs = [run(i) for i in range(COUNT)]
    assert {SIGNS[i % 4] for i in CHECK} == set(SIGNS)
    for i in CHECK:
        assert runs[i] == run(i, fast=False)
    counters = {}
    for h in ("6", "15"):
        z = [(r["products"][h], r["s"] == r["t"]) for r in runs]
        counters[h] = dict(
            correct=sum((p == 1) == label for p, label in z),
            unsigned_correct=sum((abs(p) == 1) == label for p, label in z),
            same_sign_correct=sum((p > 0) == label for p, label in z),
        )
    return dict(
        seed=SEED,
        total=COUNT,
        native_checks=list(CHECK),
        delivery_rounds=delivered(start.opening(1, 1)),
        controls=counters,
        runs=runs,
    )


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    print(verify()["controls"])
