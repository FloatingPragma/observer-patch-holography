"""Reorder two native upper-doublet holds before the 5–19 strict comparison."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def preparation(graph, sign, funded=True):
    loads = np.ones(20, int)
    loads[5], loads[19] = 1 + sign, 1 - sign
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[3]
    law.reserve2[:] = duet.MINIMUM2
    if funded:
        law.reserve2[[1, 5, 15]] += 1
    law.energy2 = law.total()
    return law


def hold(law, other, sign):
    pair = tuple(sorted((5, other)))
    setting = int((5 == pair[0]) == (sign > 0))
    return event(law, pair, setting)


def probability(replies, bits):
    return float(
        np.prod([r["probabilities"][i] for r, i in zip(replies, bits, strict=True)])
    )


def match_weight(law, pending):
    return duet.OFFER_WEIGHTS[0] / 60 / float(touch(law, pending))


def prefix(graph, sign, word):
    law = preparation(graph, sign)
    address = ready = 1.0
    for j, (other, active) in enumerate(word):
        pending = {5, 19} | {h for h, _ in word[j:]}
        op = hold(law, other, sign)
        factor = match_weight(law, pending)
        bits = [0, 0]
        if not active:
            bits[law.actors(op).index(other)] = 1
        row, replies = law.compare(op, Branch(bits))
        assert row["outcome"] == ("odd" if active else "waiting")
        assert row["before"] == row["after"]
        address *= factor
        ready *= probability(replies, bits)
    assert law.electric @ law.electric == 0 and law.load[5] == 1 + sign
    assert law.reserve2[[1, 5, 15, 19]].tolist() == [7, 7, 7, 6]
    return law, address, ready


def comparison(graph, sign, bit, word):
    law, address, ready = prefix(graph, sign, word)
    op = event(law, (5, 19), bit)
    address *= match_weight(law, {5, 19})
    branches, row = pair_branches(law, op)
    assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 8]
    incoming = np.kron(*law.hands[[5, 19]])
    phases = np.zeros((5, 5))
    work = np.zeros((3, 3))
    for key, K in branches.items():
        if key[:2] == (0, 0):
            weight = np.linalg.norm(K @ incoming) ** 2
            phases[key[4], key[5]] += weight
            work[key[2], key[3]] += weight
    admitted = phases.sum()
    check(work.sum(), admitted)
    phases /= admitted
    work /= admitted
    upper_work = (1 - duet.STRENGTH) / 3 + duet.STRENGTH * np.array([0, 0, 1])
    check(work, np.outer(upper_work, upper_work))
    tags = phases.sum(axis=0)
    check(tags[[1, 2]], 0)
    check(tags[0], tags[3])
    check(phases, np.outer(phases.sum(axis=1), tags))
    # Check an actual positive native branch, and separately the supplied
    # energy-basis analyser of the archived upper-only preparation.
    native = deepcopy(law)
    record, reports = native.compare(op, Branch((0, 0, 2, 2, 4, 4)))
    assert record["outcome"] == "strict"
    check(reports[-1]["probabilities"], tags)
    calibration = deepcopy(law)
    energy_basis = {5: np.eye(5), 19: np.eye(5)}
    _, calibrated = calibration.compare(
        op, Branch((0, 0, 2, 2, 3, 4)), analyser_override=energy_basis
    )
    check(calibrated[-1]["probabilities"][4], tags[4])
    check(calibrated[-1]["probabilities"][3], tags[0] + tags[3])
    prior = address * ready * admitted
    # Optional full placement control: both local partners remain fresh
    # until after the strict event, followed by a face with each one in turn.
    # Summing the marker replies introduces no selection on the strict tags.
    marked = None
    if {other for other, _ in word} == {1, 15}:
        (first_face,) = [
            i for i, homes in enumerate(law.face_homes) if {1, 5, 19} <= set(homes)
        ]
        (second_face,) = [
            i for i, homes in enumerate(law.face_homes) if {15, 5, 19} <= set(homes)
        ]
        assert (
            15 not in law.face_homes[first_face]
            and 1 not in law.face_homes[second_face]
        )
        for i in (first_face, second_face):
            test = deepcopy(native)
            op_face = duet.Opportunity("face", i, 0)
            item, _ = test.compare(op_face, Branch((0,) * 5))
            assert item["outcome"] == "stable" and item["before"] == item["after"]
        all_pending = float(touch(law, {1, 5, 15, 19}))
        last_pending = float(touch(law, {5, 15, 19}))
        x = duet.OFFER_WEIGHTS[0] / 60
        f = duet.OFFER_WEIGHTS[1] / 12
        protected = (
            (x / all_pending) ** 3
            * (f / all_pending)
            * (f / last_pending)
            * ready
            * admitted
        )
        marked = dict(
            faces=[first_face, second_face],
            before_tags=float(protected),
            phase4_per_opening=float(protected * tags[4]),
        )
    return dict(
        word=[[other, "hold" if active else "wait"] for other, active in word],
        address_match=float(address),
        prefix_answers=ready,
        strict_ready=float(admitted),
        before_tags=float(prior),
        work=work.tolist(),
        phase_at_19=tags.tolist(),
        phase4=float(tags[4]),
        energy_basis_phase4=float(calibrated[-1]["probabilities"][4]),
        phase4_per_opening=float(prior * tags[4]),
        protected_placement=marked,
    )


def archive_scope(graph, sign):
    """Check the post-strict invariant with the supplied upper energy analyser."""
    law = preparation(graph, sign, funded=False)
    op = event(law, (5, 19), 0)
    row, _ = law.compare(
        op, Branch((0, 0, 2, 2, 3, 3)), analyser_override={5: np.eye(5), 19: np.eye(5)}
    )
    assert row["after"]["reserve2"] == [7, 7] and np.all(law.load == 1)
    assert (
        law.electric @ law.electric == 1
        and np.max(abs(law.cycles.T @ law.electric)) == 1
    )
    check(law.hands[:, :3], 0)
    count = 0
    for kind, n, choices in (("load", 30, 2), ("reserve", 30, 2), ("face", 12, 5)):
        for i, bit in product(range(n), range(choices)):
            trial = deepcopy(law)
            trial.apply(duet.Opportunity(kind, i, bit))
            assert np.all(trial.load == 1)
            np.testing.assert_array_equal(trial.electric, law.electric)
            count += 1
    # Quiet work meters are disabled. The strict repair exhausted the loads
    # that could trigger a new single detector under the ordinary rule.
    _, reports = law.compare(event(law, (5, 19), 0), Branch((0, 0)))
    assert len(reports) == 2 and all(r["kind"] == "readiness" for r in reports)
    return count


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    rows = []
    for sign in (-1, 1):
        for bit in (0, 1):
            a = comparison(graph, sign, bit, [(1, True), (15, True)])
            b = comparison(graph, sign, bit, [(15, True), (1, True)])
            for k in (
                "address_match",
                "prefix_answers",
                "strict_ready",
                "before_tags",
                "work",
            ):
                check(a[k], b[k])
            check(
                a["protected_placement"]["before_tags"],
                b["protected_placement"]["before_tags"],
            )
            assert abs(b["phase4"] - a["phase4"]) > 0.01
            control_a = comparison(graph, sign, bit, [(1, True), (1, False)])
            control_b = comparison(graph, sign, bit, [(1, False), (1, True)])
            for k in (
                "address_match",
                "prefix_answers",
                "strict_ready",
                "before_tags",
                "work",
                "phase_at_19",
            ):
                check(control_a[k], control_b[k])
            rows.append(
                dict(
                    sign=sign,
                    strict_setting=bit,
                    distinct_port=[a, b],
                    same_port_control=[control_a, control_b],
                    phase4_contrast=b["phase4"] - a["phase4"],
                    contrast_per_opening=b["phase4_per_opening"]
                    - a["phase4_per_opening"],
                )
            )
    return dict(
        archive_settings_checked=sum(archive_scope(graph, s) for s in (-1, 1)),
        panels=rows,
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text())):
        raise ValueError("Upper order comparison changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
