"""Read a travelling doublet's polarization through a later funded sign move."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
READ_TAGS = (0, 3, 4)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def embedded(ray):
    hand = np.zeros(5, complex)
    hand[3:] = ray / np.linalg.norm(ray)
    return hand


def matched(law, opportunity, pending):
    return (
        duet.OFFER_WEIGHTS[0 if opportunity.kind == "load" else 2]
        / 60
        / float(touch(law, pending))
    )


def opening(graph, sign, ray):
    loads = np.ones(20, int)
    loads[0], loads[2], loads[9] = 1 + sign, 1 - sign, 2
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.hands[0] = embedded(ray)
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[[0, 1, 18]] += 1
    law.energy2 = law.total()
    return law


def probability(replies, indices):
    return float(
        np.prod([r["probabilities"][i] for r, i in zip(replies, indices, strict=True)])
    )


def departure(graph, sign, ray):
    law = opening(graph, sign, ray)
    op = event(law, (0, 1), int(sign < 0))
    setting = matched(law, op, {0, 1, 2, 9, 18})
    key = (0, 0, 2, 4)
    row, reports = law.compare(op, Branch(key))
    assert row["outcome"] == "odd" and law.load[1] == 1 + sign
    assert law.reserve2[1] == law.reserve2[2] == law.reserve2[9] == 6
    assert law.reserve2[18] == 7
    return law, setting * probability(reports, key)


def downstream(law):
    """One native payment gates a surviving third sign's next displacement."""
    assert law.load[2] == 1 and law.load[9] == 2 and law.load[18] == 1
    assert law.reserve2[[2, 9, 18]].tolist() == [7, 6, 7]
    original = deepcopy(law)
    move = event(law, (9, 18), 0)
    blocked, _ = original.compare(move, Branch((0, 0)))
    assert blocked["outcome"] == "insufficient_reserve"
    assert blocked["before"] == blocked["after"]
    pay = event(law, (2, 9), 0, "reserve")
    payment_match = matched(law, pay, {2, 9, 18})
    row, replies = law.compare(pay, Branch((0, 0)))
    assert row["outcome"] == "transferred" and law.reserve2[[2, 9, 18]].tolist() == [
        6,
        7,
        7,
    ]
    payment = payment_match * probability(replies, (0, 0))
    movement_match = matched(law, move, {9, 18})
    row, replies = law.compare(move, Branch((0, 0)))
    assert row["outcome"] == "odd" and law.load[18] == 2
    assert row["before"]["electric"] == [0] and row["after"]["electric"] == [-1]
    assert sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"]) == 2
    return dict(
        payment=payment,
        move_given_payment=movement_match * probability(replies[:2], (0, 0)),
        joint=payment * movement_match * probability(replies[:2], (0, 0)),
    )


def calibration(graph):
    values = {}
    for t in READ_TAGS:
        loads = np.ones(20, int)
        loads[9] = 2
        law = duet.ExponentialRepair(loads, *graph)
        law.reserve2[:] = duet.MINIMUM2
        law.reserve2[[2, 18]] += 1
        law.energy2 = law.total()
        law.hands[:] = np.eye(5)[4]
        law.hands[2] = duet.basis(2)[:, t]
        values[t] = downstream(law)
    check(list(values[0].values()), list(values[3].values()))
    assert values[4]["joint"] > values[0]["joint"]
    return values


def strict_panel(graph, sign, bit, ray, cal):
    law, launch = departure(graph, sign, ray)
    op = event(law, (1, 2), bit)
    address = matched(law, op, {1, 2, 9, 18})
    branches, row = pair_branches(law, op)
    assert row["outcome"] == "strict"
    pair = np.kron(*law.hands[[1, 2]])
    table = np.zeros((5, 5))
    work = np.zeros((3, 3))
    for key, kraus in branches.items():
        if key[:2] == (0, 0):
            mass = np.linalg.norm(kraus @ pair) ** 2
            table[key[4], key[5]] += mass
            work[key[2], key[3]] += mass
    strict_mass = table.sum()
    table /= strict_mass
    work /= strict_mass
    upper_work = (1 - duet.STRENGTH) / 3 + duet.STRENGTH * np.array([0, 0, 1])
    check(work, np.outer(upper_work, upper_work))
    tags = table.sum(axis=0)
    check(tags[[1, 2]], 0)
    check(tags[0], tags[3])
    check(table, np.outer(table.sum(axis=1), tags))
    gate = 0.0
    conditional = {}
    # All work and phase outcomes at 1 have been summed in table. A positive
    # representative from each tag at 2 checks the subsequent native gate.
    at1 = int(np.argmax(table.sum(axis=1)))
    for t in READ_TAGS:
        if tags[t] < 1e-14:
            continue
        trial = deepcopy(law)
        key = (0, 0, 2, 2, at1, t)
        strict, replies = trial.compare(op, Branch(key))
        assert strict["outcome"] == "strict"
        check(replies[-1]["probabilities"], tags)
        check(abs(np.vdot(trial.hands[2], duet.basis(2)[:, t])), 1)
        assert trial.electric @ trial.electric == 2
        native = downstream(trial)
        check(list(native.values()), list(cal[t].values()))
        gate += tags[t] * native["joint"]
        conditional[str(t)] = native["joint"]
    inferred = (gate - cal[0]["joint"]) / (cal[4]["joint"] - cal[0]["joint"])
    check(inferred, tags[4])
    before_read = launch * address * strict_mass
    return dict(
        prior_mass=float(before_read),
        phase4=float(tags[4]),
        inferred_phase4=float(inferred),
        gate=float(gate),
        joint_per_opening=float(before_read * gate),
        gate_given_tag=conditional,
        joint_phase_table=table.tolist(),
    )


def bloch(ray):
    v = ray / np.linalg.norm(ray)
    return np.array([np.vdot(v, sigma @ v).real for sigma in PAULI])


def analyze(graph, sign, cal):
    records = {}
    axes = []
    held_ray = np.array([2, 1 + 1j]) / np.sqrt(6)
    directions = {
        "x+": np.array([1, 1]) / np.sqrt(2),
        "x-": np.array([1, -1]) / np.sqrt(2),
        "y+": np.array([1, 1j]) / np.sqrt(2),
        "y-": np.array([1, -1j]) / np.sqrt(2),
        "z+": np.array([1, 0]),
        "z-": np.array([0, 1]),
    }
    for bit in (0, 1):
        rows = {
            name: strict_panel(graph, sign, bit, ray, cal)
            for name, ray in directions.items()
        }
        axis = np.array(
            [
                rows[k + "+"]["inferred_phase4"] - rows[k + "-"]["inferred_phase4"]
                for k in "xyz"
            ]
        )
        for k in "xyz":
            check(
                rows[k + "+"]["inferred_phase4"] + rows[k + "-"]["inferred_phase4"], 1
            )
        check(np.linalg.norm(axis), 1)
        for result in rows.values():
            check(result["prior_mass"], rows["x+"]["prior_mass"])
        held = strict_panel(graph, sign, bit, held_ray, cal)
        expectation = (1 + axis @ bloch(held_ray)) / 2
        check(held["phase4"], expectation)
        check(
            held["gate"],
            cal[0]["joint"] + (cal[4]["joint"] - cal[0]["joint"]) * expectation,
        )
        records[str(bit)] = dict(
            axis=axis.tolist(),
            states=rows,
            held=dict(prediction=float(expectation), actual=held),
        )
        axes.append(axis)
    a, b = axes
    dot = float(a @ b)
    # The two settings differ by pi/3 about the port-0 doublet axis.
    expected_dot = 0.5 + 0.5 * duet.ports.M[0, 2] ** 2
    check(dot, expected_dot)
    v = b - dot * a
    v /= np.linalg.norm(v)
    _, basis = np.linalg.eigh(np.einsum("i,ijk->jk", v, PAULI))
    controls = {}
    for bit in (0, 1):
        rows = [strict_panel(graph, sign, bit, ray, cal) for ray in basis.T]
        contrast = rows[1]["phase4"] - rows[0]["phase4"]
        check(contrast, axes[bit] @ v)
        if bit == 0:
            check(rows[0]["joint_phase_table"], rows[1]["joint_phase_table"])
            check(rows[0]["joint_per_opening"], rows[1]["joint_per_opening"])
        else:
            assert contrast > 0.3
        controls[str(bit)] = dict(
            states=rows,
            phase4_contrast=contrast,
            gate_contrast=rows[1]["gate"] - rows[0]["gate"],
        )
    return dict(
        sign=sign,
        settings=records,
        axes_dot=dot,
        predicted_axes_dot=float(expected_dot),
        axes_angle=float(np.arccos(dot)),
        blind_direction=v.tolist(),
        blind_and_rotated=controls,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    cal = calibration(graph)
    rows = [analyze(graph, sign, cal) for sign in (1, -1)]
    for r in rows:
        assert r["blind_and_rotated"]["1"]["gate_contrast"] > 1e-5
    return dict(calibration={str(key): value for key, value in cal.items()}, signs=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Polarization comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
