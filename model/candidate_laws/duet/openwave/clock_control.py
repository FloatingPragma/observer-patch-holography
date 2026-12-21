"""A clock/readout control with complementary loads and signed endpoint work."""

from copy import deepcopy
import json
from math import acos, log, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .release import touch
from .return_clock import recurrence, run
from .rotation import Branch

RECEIPT = Path(__file__).with_suffix(".json")
EYE = np.eye(5, dtype=complex)
ACTIVE = {0, 1, 4, 6}
SIGNS = np.array([1, 0, 0, -1, 0])
AGES = 8


def opening(graph, charge, arm, extra):
    loads = np.ones(20, int)
    loads[0], loads[4] = 0, 2
    if charge == -1:
        loads = 2 - loads
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = EYE[3]
    law.hands[1] = EYE[arm]
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[[0, 1, 4]] = [7, 8 + extra, 7]
    law.energy2 = law.total()
    law.check()
    return law


def event(law, a, b, choice, kind="load"):
    ix = law.mesh.pair.tolist().index([a, b])
    return duet.Opportunity(kind, ix, choice)


def oriented(choice, charge):
    return choice if charge == 1 else 1 - choice


def setting_weight(law, endpoint, age):
    """Use each participant's first local questions through its last listed reply."""
    word = [((0, 1), "load"), *[((0, 6), "reserve")] * (age - 1), ((0, endpoint), "load")]
    remaining = set()
    weight = 1.0
    for homes, kind in reversed(word):
        remaining.update(homes)
        offers = duet.OFFER_WEIGHTS[0 if kind == "load" else 2] / 60
        weight *= offers / float(touch(law, remaining))
    return weight


def complete(law, endpoint, contacts):
    """One positive branch after the scored event, including consent and delivery."""
    other = 4 if endpoint == 1 else 1
    final = event(law, 0, other, 0)
    row, _ = law.compare(final, Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(law.load == 1)
    contacts = [*contacts, law.actors(final)]
    while True:
        active = np.flatnonzero(2 * abs(law.cycles.T @ law.electric) > np.sum(law.cycles**2, axis=0))
        if not len(active):
            break
        face = duet.Opportunity("face", int(active[0]), 0)
        row, _ = law.compare(face, Branch((0,) * len(law.actors(face))))
        assert row["outcome"] == "released"
        contacts.append(law.actors(face))
    neighbors = [[] for _ in range(law.mesh.n)]
    for a, b in law.mesh.pair:
        neighbors[a].append(b)
        neighbors[b].append(a)
    journals = [set() for _ in neighbors]
    for k, actors in enumerate(contacts):
        for home in actors:
            journals[home].add(k)
    versions = 0
    while not all(len(journal) == len(contacts) for journal in journals):
        journals = [j.union(*(journals[h] for h in neighbors[i])) for i, j in enumerate(journals)]
        versions += 1
    law.check()
    return dict(delivery_versions=versions, final_price2=law.total())


def read_case(graph, charge, endpoint, incoming="upper", extra=0):
    arms = (3, 4) if incoming == "upper" else (0,)
    signs = (0, 3, 4) if incoming == "upper" else (0, 3)
    joint = np.zeros((AGES, 3, 5, 5))
    # Joint initial works and phase labels, prior to a scored return/fresh transfer.
    born = np.zeros((3, 5))
    example = None
    template = opening(graph, charge, arms[0], extra)
    for arm in arms:
        for work in duet.LEVELS:
            k = duet.LEVELS.index(work)
            for sign in signs:
                law = opening(graph, charge, arm, extra)
                first = event(law, 0, 1, oriented(1, charge))
                row, replies = run(law, first, "ready", "ready", work, sign)
                assert row["outcome"] == "odd"
                assert row["after"]["load"] == [1, 1 - charge]
                assert row["after"]["electric"] == [charge]
                assert row["after"]["reserve2"] == [7 + extra, 6]
                assert replies[-1]["home"] == 0 and replies[-1]["analyser"] == "native"
                b = (
                    replies[0]["probabilities"][0]
                    * replies[1]["probabilities"][0]
                    * replies[2]["probabilities"][k]
                    * replies[3]["probabilities"][sign]
                    / len(arms)
                )
                born[k, sign] += b
                weight = b
                for age in range(1, AGES + 1):
                    for final_k, final_work in enumerate(duet.LEVELS):
                        trial = deepcopy(law)
                        last = event(trial, 0, endpoint, oriented(int(endpoint == 4), charge))
                        terminal, q = trial.compare(last, Branch((0, 0, final_k)))
                        assert terminal["outcome"] == "odd"
                        assert q[-1]["home"] == endpoint and q[-1]["analyser"] == "native"
                        p = (
                            weight
                            * q[0]["probabilities"][0]
                            * q[1]["probabilities"][0]
                            * q[2]["probabilities"][final_k]
                        )
                        joint[age - 1, final_k, :, sign] += p * np.array(q[3]["probabilities"])
                        assert terminal["before"]["reserve2"][0] == 7 + extra
                        assert terminal["before"]["electric"] == [charge if endpoint == 1 else 0]
                        assert terminal["after"]["electric"] == [0 if endpoint == 1 else charge]
                        assert terminal["after"]["load"] == [
                            1 - charge if endpoint == 1 else 1 + charge,
                            1,
                        ]
                        assert terminal["after"]["reserve2"][1] == 7 + extra + (
                            1 if endpoint == 1 else -1
                        )
                        if example is None:
                            example = dict(
                                initial_receipt=row,
                                terminal_receipt=terminal,
                                receiver_work_labels=[list(v) for v in q[2]["store_levels"]],
                                **complete(trial, endpoint, [(0, 1), (0, endpoint)]),
                            )
                    if age < AGES:
                        middle = event(law, 0, 6, 1, "reserve")
                        hold, replies = run(law, middle, "ready", "ready")
                        assert hold["outcome"] == "empty_reserve" and hold["before"] == hold["after"]
                        weight *= replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
    birth_weight = float(born.sum())
    phase_weights = born.sum(axis=0) / birth_weight
    # The calibrated incoming mixture and the native e0/e3 basis imply
    # these prior populations without conditioning on the realized phase sign.
    np.testing.assert_allclose(
        phase_weights,
        [0.25, 0, 0, 0.25, 0.5] if incoming == "upper" else [0.5, 0, 0, 0.5, 0],
        atol=1e-12,
        rtol=0,
    )
    # Work-only inference. The middle group has no population at the
    # birth. The rotation is axial and the upper input, when present,
    # is uniform, so the native analyser leaves half the e4 weight
    # as an excess over the equally divided e0/e3 contribution.
    floor = float(born[1].sum() / birth_weight)
    born_work3 = float(born[2].sum() / birth_weight)
    input_upper = (born_work3 - floor) / (1 - 3 * floor)
    birth_odds = (2 + input_upper) / (2 - input_upper)
    np.testing.assert_allclose(birth_odds, 3 if incoming == "upper" else 1, atol=1e-12, rtol=0)
    rows = []
    for age, table in enumerate(joint, 1):
        chance = float(table.sum())
        f = float(table[2].sum() / chance)
        odds = (f - floor) / (1 - 2 * floor - f)
        gap = log(odds / birth_odds)
        # Restore the matched-setting probability. Scores for all other
        # histories are zero. No proposal count serves as elapsed time.
        offer_weight = setting_weight(template, endpoint, age)
        sign_score = float(SIGNS @ table.sum(axis=0) @ SIGNS)
        rows.append(
            dict(
                age=age,
                source_ticks_since_birth=age,
                receiver_ticks_since_opening=2 if endpoint == 1 else 1,
                setting_probability=offer_weight,
                scaled_probability=chance,
                joint_probability=chance * offer_weight,
                signed=sign_score,
                unconditional_signed=sign_score * offer_weight,
                returned_work3=f,
                work_log_odds_shift=gap,
            )
        )
    a, b, error = recurrence(rows)
    assert b < 0 and error < 1e-12
    frequency = acos(a / (2 * sqrt(-b)))
    first_gap = rows[0]["work_log_odds_shift"]
    for row in rows:
        np.testing.assert_allclose(
            row["work_log_odds_shift"], row["age"] * first_gap, atol=1e-11, rtol=0
        )
    np.testing.assert_allclose(frequency, first_gap, atol=1e-11, rtol=0)
    return dict(
        charge=charge,
        endpoint=endpoint,
        incoming=incoming,
        extra_half_units=extra,
        initial_work3=born_work3,
        work_floor=floor,
        birth_probability=float(
            (duet.OFFER_WEIGHTS[0] / 60) / float(touch(template, {0, 1})) * birth_weight
        ),
        phase_weights=phase_weights.tolist(),
        work_gap=first_gap,
        phase_frequency=frequency,
        recurrence=[a, b],
        max_held_residual=error,
        rows=rows,
        evidence=example,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    rows = [read_case(graph, charge, endpoint) for charge in (1, -1) for endpoint in (1, 4)]
    rows += [
        read_case(graph, 1, 1, incoming="ground"),
        read_case(graph, 1, 1, extra=2),
    ]
    gap = rows[0]["work_gap"]
    np.testing.assert_allclose([row["work_gap"] for row in rows], gap, atol=1e-11, rtol=0)
    np.testing.assert_allclose([row["phase_frequency"] for row in rows], gap, atol=1e-11, rtol=0)
    # Complement changes charge and the signed readout, not the paid
    # load/field work or the frequency of the analyser-created clock.
    for positive, negative in zip(rows[:2], rows[2:4], strict=True):
        for name in ("initial_receipt", "terminal_receipt"):
            a, b = positive["evidence"][name], negative["evidence"][name]
            for stage in ("before", "after"):
                assert a[stage]["reserve2"] == b[stage]["reserve2"]
                assert a[stage]["load"] == [2 - x for x in b[stage]["load"]]
                assert a[stage]["electric"] == [-x for x in b[stage]["electric"]]
        for a, b in zip(positive["rows"], negative["rows"], strict=True):
            for k in ("returned_work3", "joint_probability", "work_log_odds_shift"):
                np.testing.assert_allclose(a[k], b[k], atol=1e-12, rtol=0)
    assert abs(rows[0]["initial_work3"] - rows[4]["initial_work3"]) > 0.59
    assert rows[5]["evidence"]["terminal_receipt"]["before"]["reserve2"][0] == 9
    return dict(active_homes=sorted(ACTIVE), cases=rows)


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text())):
        raise ValueError("Clock-control receipt changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
