"""One complementary pair, a strict trigger and a five-face release from blank edges."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import comb, isclose
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
PATH = (0, 1, 2, 9, 18, 13, 12, 11)
FACES = (3, 8, 1, 9, 5)
LISTENERS = (14, 19, 5, 15, 6)
ENDS = (10, 16)


def opening(sign=1, endpoint=10):
    assert sign in (1, -1) and endpoint in ENDS
    load = np.ones(20, int)
    load[0] += sign
    load[endpoint] -= sign
    sim = law.ExponentialRepair(load, *apparatus()[0])
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = 6
    sim.reserve2[list(PATH)] = 7
    sim.reserve2[0] = 13
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    return sim


def proposals(sim, sign, endpoint, choice):
    for a, b in zip(PATH, PATH[1:]):
        bit = int((a < b) == (sign < 0))
        yield event(sim, tuple(sorted((a, b))), bit)
    yield event(sim, tuple(sorted((11, endpoint))), choice)


def prepare(sign=1, endpoint=10, choice=0):
    """Native representative immediately after strict. All work labels give the same rays."""
    sim = opening(sign, endpoint)
    for i, op in enumerate(proposals(sim, sign, endpoint, choice)):
        strict = i == 7
        key = (0, 0, 2, 2, 4, 4) if strict else (0, 0, 2, 4)
        rec, answers = sim.compare(op, Branch(key))
        assert rec["outcome"] == ("strict" if strict else "odd")
        assert all(r["answer"] == 4 for r in answers if r["kind"] == "phase")
    assert (sim.load == 1).all()
    assert all(abs(x[4]) > 1 - 1e-12 for x in sim.hands)
    return sim


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def contrasts(sim):
    return sim.cycles.T @ sim.electric


def ledger(sim):
    return [
        int(sim.reserve2.sum() - 120),
        int(sim.electric @ sim.electric),
        int(np.sum((sim.load - 1) ** 2)),
    ]


def count_preparation(sign, endpoint, choice):
    sim = opening(sign, endpoint)
    rows = []
    matching = approval = 1.0
    for i, op in enumerate(proposals(sim, sign, endpoint, choice)):
        strict = i == 7
        assert np.max(abs(contrasts(sim))) <= 2
        assert ledger(sim) == [14 - 2 * i, i, 2]
        if strict:
            assert (sim.reserve2 == 6).all()
            assert sim.load[11] == 1 + sign and sim.load[endpoint] == 1 - sign
        # Every meter on a new single is used. Sum all native work answers.
        chance = 0.0
        count = 1 + int(strict)
        rays = None
        for works in product(range(3), repeat=count):
            trial = deepcopy(sim)
            branch = (0, 0) + works + (4,) * count
            rec, replies = trial.compare(op, Branch(branch))
            assert rec["outcome"] == ("strict" if strict else "odd")
            assert len(replies) == len(branch)
            assert all(
                a["kind"] == "phase" and a["answer"] == 4 and a["analyser"] == "native"
                for a in replies[-count:]
            )
            if rays is None:
                rays = trial.hands
            check(abs((rays.conj() * trial.hands).sum(axis=1)), 1)
            chance += np.prod(
                [a["probabilities"][j] for a, j in zip(replies, branch, strict=True)]
            )
        # Independently sum the same outcome on the two-hand instrument.
        branches, _ = pair_branches(sim, op)
        psi = np.kron(*sim.hands[list(sim.actors(op))])
        check(
            chance,
            sum(
                np.linalg.norm(k @ psi) ** 2
                for key, k in branches.items()
                if key[:2] == (0, 0) and key[-count:] == (4,) * count
            ),
        )
        p = replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
        assert 0 < chance <= p + 1e-12
        matching *= chance
        approval *= p
        sim = trial
        check(sim.hands[:, :3], 0)
        rows.append(
            dict(
                pair=list(map(int, sim.actors(op))),
                choice=int(op.choice),
                both_ready=float(p),
                ready_and_tag4=float(chance),
                ledger=ledger(sim),
                contrasts=contrasts(sim).tolist(),
            )
        )
    assert ledger(sim) == [2, 8, 0] and np.flatnonzero(
        sim.reserve2 - 6
    ).tolist() == sorted((11, endpoint))
    representative = prepare(sign, endpoint, choice)
    check(sim.hands, representative.hands)
    unit = Fraction(str(law.OFFER_WEIGHTS[0])) / 60
    assert unit == Fraction(13, 1200)
    return sim, dict(
        steps=rows,
        all_ready=float(approval),
        tags_given_ready=float(matching / approval),
        ready_and_tags=float(matching),
        exact_next_eight_offers=float(matching) * float(unit**8),
    )


def word_before_strict(sign, endpoint):
    sim = opening(sign, endpoint)
    for op in list(proposals(sim, sign, endpoint, 0))[:-1]:
        sim.compare(op, Branch((0, 0, 2, 4)))
        assert max(abs(contrasts(sim))) <= 2
    assert (sim.reserve2 == 6).all()
    exits = []
    for kind, n, bits in (("load", 30, 2), ("reserve", 30, 2), ("face", 12, 5)):
        for index, bit in product(range(n), range(bits)):
            op = law.Opportunity(kind, index, bit)
            rec = deepcopy(sim).apply(op)
            if rec["before"] != rec["after"]:
                assert kind == "load"
                exits.append((tuple(map(int, sim.actors(op))), rec["outcome"]))
    assert sorted(exits) == sorted(
        [((11, 12), "odd")] + [(tuple(sorted((11, endpoint))), "strict")] * 2
    )
    return sim


def releases(sim, sign, endpoint):
    sim = deepcopy(sim)
    assert np.all(sim.load == 1)
    _, adj, bound = apparatus()
    assert law.sphere._consent(sim.load, np.asarray(adj).T, bound) == 0
    expected = FACES if endpoint == 10 else ()
    rows = []
    previous = {11, endpoint}
    # All prices are at least 3. Full integer support in a stage follows
    # by routing any finite number of halves along the connected graph.
    for j in range(len(expected) + 1):
        assert ledger(sim) == [2 + 2 * j, 8 - j, 0]
        ref = contrasts(sim)
        active = np.flatnonzero(abs(ref) > 2).tolist()
        assert active == list(expected[j : j + 1])
        changed = {}
        for f, slot in product(range(12), range(5)):
            trial = deepcopy(sim)
            op = law.Opportunity("face", f, slot)
            rec = trial.apply(op)
            if f not in active:
                assert rec["outcome"] == "stable" and rec["before"] == rec["after"]
                continue
            assert rec["outcome"] == "released"
            payee = trial.actors(op)[slot]
            check(trial.reserve2 - sim.reserve2, 2 * np.eye(20, dtype=int)[payee])
            changed[payee] = trial
        rows.append(
            dict(
                ledger=ledger(sim),
                contrasts=ref.tolist(),
                active=active,
                spare_distributions=comb(19 + 2 + 2 * j, 2 + 2 * j),
            )
        )
        if not active:
            assert not changed
            break
        f = active[0]
        assert ref[f] == sign * (3, -3, -3, 3, -3)[j]
        assert set(changed) == set(sim.face_homes[f])
        assert all(
            np.array_equal(t.electric, changed[LISTENERS[j]].electric)
            for t in changed.values()
        )
        shared = previous & set(sim.face_homes[f])
        assert len(shared) == 2
        rows[-1]["common_homes"] = sorted(shared)
        previous = set(sim.face_homes[f])
        # Positive branch with five distinct credits, no transfer between homes.
        slot = sim.face_homes[f].index(LISTENERS[j])
        rec, _ = sim.compare(law.Opportunity("face", f, slot), Branch((0,) * 5))
        assert rec["outcome"] == "released"
        check(sim.electric, changed[LISTENERS[j]].electric)
        check(sim.reserve2, changed[LISTENERS[j]].reserve2)
    assert not set(LISTENERS).intersection((*PATH, 10, 16))
    if expected:
        assert np.all(sim.reserve2[list(LISTENERS)] == 8)
        assert [f for f in expected if 6 in sim.face_homes[f]] == [5]
    # For immediate settlement, at least one member of the last face
    # has just received two halves. Afterwards all splits are possible.
    at_stop = (
        sum(
            (-1) ** (i + 1) * comb(5, i) * comb(31 - 2 * i, 12 - 2 * i)
            for i in range(1, 6)
        )
        if expected
        else 1
    )
    return dict(
        stages=rows, at_settlement=at_stop, example_prices2=sim.reserve2.tolist()
    )


def structural():
    """Check all short cycles, shortest serial trails and delivery on this L0 graph."""
    sim = opening()
    _, adj, bound = apparatus()
    nb = [{} for _ in range(20)]
    for e, (a, b) in enumerate(sim.mesh.pair.tolist()):
        nb[a][b] = (e, -sim.cycles[e])
        nb[b][a] = (e, sim.cycles[e])
    assert all(set(n) == set(j) for n, j in zip(nb, adj, strict=True))
    journal = [1 << h for h in range(20)]
    for _ in range(bound):
        journal = [
            m | journal[a] | journal[b] | journal[c]
            for m, (a, b, c) in zip(journal, adj, strict=True)
        ]
    assert set(journal) == {(1 << 20) - 1}
    gram = sim.cycles.T @ sim.cycles
    assert (np.diag(gram) == 5).all()
    small = set()
    counted = [0] * 8
    long = [0] * 8
    short = []

    def visit(path, edges, contrast, stable_prefix):
        n = len(path)
        for b, (e, d) in nb[path[-1]].items():
            if b in path:
                if b == path[0] and 3 <= n <= 7:
                    small.add(frozenset((*edges, e)))
                continue
            new = contrast + d
            if n <= 7:
                short.append(new)
                if n <= 2:
                    short.extend(new + gram)
                    short.extend(new - gram)
            if stable_prefix:
                counted[n - 1] += 1
                current = new
                for _ in range(5):
                    active = np.flatnonzero(abs(current) > 2)
                    if len(active) != 1:
                        break
                    f = active[0]
                    current = current - np.sign(current[f]) * gram[:, f]
                else:
                    long[n - 1] += 1
            if n < 8:
                visit(
                    (*path, b),
                    (*edges, e),
                    new,
                    stable_prefix and np.max(abs(new)) <= 2,
                )

    for a in range(20):
        visit((a,), (), np.zeros(12, int), True)
    assert len(small) == 12 and small == set(map(frozenset, sim.face_edges))
    assert long[:-1] == [0] * 7 and long[-1] > 0
    # Any integer flow with one unit source, one sink and sum |e| <= 7
    # splits into a simple directed path plus at most one pentagon.
    # Include overlaps with cancelling signs too, a harmless superset.
    words = np.array(short)
    counts = [len(words)]
    for _ in range(5):
        i, f = np.where(abs(words) > 2)
        words = words[i] - np.sign(words[i, f])[:, None] * gram[f]
        counts.append(len(words))
    assert counts[-1] == 0
    return dict(
        delivery_rounds=bound,
        simple_cycles_through_seven=len(small),
        short_flow_words_after_each_release=counts,
        stable_prefix_paths_by_length=counted,
        first_five_forced_by_length=long,
    )


def collect():
    support = structural()
    panels = []
    for sign, endpoint in product((1, -1), ENDS):
        before = word_before_strict(sign, endpoint)
        choices = []
        for choice in range(2):
            sim, stats = count_preparation(sign, endpoint, choice)
            after = releases(sim, sign, endpoint)
            if choice == 0:
                held = after
            assert held == after
            choices.append(stats)
        panels.append(
            dict(
                sign=sign,
                endpoint=endpoint,
                prestrict=contrasts(before).tolist(),
                preparations=choices,
                poststrict=held,
            )
        )
        assert sim.snapshot(law.Opportunity("face", 5, 0)) == dict(
            load=[1] * 5, reserve2=[6] * 5, electric=[-sign, 0, 0, 0, 0]
        )
    return dict(
        path=list(PATH),
        faces=list(FACES),
        payees=list(LISTENERS),
        structural=support,
        panels=panels,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Use assertions")
    rec = collect()
    saved = json.loads(OUT.read_text())
    assert same(rec, saved)
    # These probabilities are much smaller than the default absolute tolerance.
    for a, b in zip(rec["panels"], saved["panels"], strict=True):
        for x, y in zip(a["preparations"], b["preparations"], strict=True):
            assert isclose(
                x["exact_next_eight_offers"],
                y["exact_next_eight_offers"],
                rel_tol=1e-11,
                abs_tol=0,
            )
    return rec


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
