"""Read a written seam with two new, independently calibrated probes."""

from copy import deepcopy
from fractions import Fraction
import json
from math import atan2, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import strict
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
WRITER = (0, 1)
MOVES = {5: ((1, 5), 0), 6: ((0, 6), 1)}
ORDERS = ((5, 6), (6, 5))
EDGE_CHANCE = Fraction(13, 1200)
EYE = np.eye(5, dtype=complex)
ETA = (2 + 2 * sqrt(22)) / 15
THETA = 5 / 18


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)


def turn(sim, home, pair, choice):
    op = event(sim, pair, choice)
    angle = (2 * choice - 1) * pi / 6
    pulse = law.pulse(int(sim.mesh.port[op.index]), angle)
    return pulse if home == pair[0] else pulse.conj().T


def target(h):
    # Relative offsets 0 and pi/2 in the native frames 1 and i.
    return (EYE[0] + (1 - 2 * h) * EYE[3]) / sqrt(2)


def opening(graph, edge):
    loads = np.ones(20, int)
    loads[:2] = 1 - edge, 1 + edge
    loads[5:7] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[5:7] = 8
    if edge == 0:
        sim.reserve2[:2] = 7
    sim.hands[:] = EYE[4]
    sim.energy2 = sim.total()
    for source, (pair, bit) in MOVES.items():
        via = pair[0]
        ray = turn(sim, via, WRITER, 0).conj().T @ target(1 - via)
        # The arriving probe carries price 4 minus a half into the final question.
        levels = [(7 - 2 * k, -j) for k, j in law.HAND_ENERGIES]
        ray /= sim.readiness_amplitudes(levels)[1][0]
        ray = turn(sim, source, pair, bit).conj().T @ ray
        ray /= sim.readiness_amplitudes(sim.store_levels(source))[1][0]
        sim.hands[source] = ray / np.linalg.norm(ray)
    sim.check()
    return sim


def write(sim, edge):
    op = event(sim, WRITER, 0)
    if edge == 0:
        active = deepcopy(sim)
        record, answers = active.compare(op, Branch((0, 0)))
        assert record["outcome"] == "quiet" and len(answers) == 2
        yield [], [[float(np.prod([a["probabilities"][0] for a in answers]))]], active
        return

    ops, row = pair_branches(sim, op)
    assert row["outcome"] == "strict" and row["after"]["electric"] == [edge]
    data = strict.distribution(ops, [np.kron(*sim.hands[:2])])
    strict.direct(sim, op, data)
    # Every work result at fixed final tags gives the same outgoing rays.
    for a, b in np.ndindex(5, 5):
        mass = data[:, :, a, b]
        if not mass.any():
            continue
        assert a in (0, 3, 4) and b in (0, 3, 4)
        k, j = np.unravel_index(mass.argmax(), mass.shape)
        active = deepcopy(sim)
        active.compare(op, Branch((0, 0, k, j, a, b)))
        for h, tag in enumerate((a, b)):
            check(abs(np.vdot(active.hands[h], law.basis(h)[:, tag])), 1)
        yield [a, b], mass.tolist(), active


def arrive(sim, source):
    pair, bit = MOVES[source]
    op = event(sim, pair, bit)
    ops, row = pair_branches(sim, op)
    assert row["outcome"] == "odd" and row["after"]["reserve2"] == [7, 6]
    assert row["after"]["load"] == ([2, 1] if source == 6 else [0, 1])
    v = np.kron(*sim.hands[list(pair)])
    active, answers = sim.compare(op, Branch((0, 0)))
    assert active["outcome"] == "odd" and len(answers) == 4
    carrier = sim.hands[pair[0]]
    # Every work/phase answer is included. It acts on the other outgoing hand.
    mass = 0.0
    for key, k in ops.items():
        if key[:2] != (0, 0):
            continue
        out = (k @ v).reshape(5, 5)
        check((EYE - np.outer(carrier, carrier.conj())) @ out, 0)
        mass += np.linalg.norm(out) ** 2
    check(mass, np.prod([a["probabilities"][0] for a in answers[:2]]))
    return float(mass)


def address(sim, order):
    # Only the second arrival's pending set depends on the order.
    pending = ({0, 1, 5, 6}, {0, 1, 5, 6}, {0, 1, order[1]}, {0, 1})
    result = Fraction(1)
    for homes in pending:
        result *= EDGE_CHANCE / touch(sim, homes)
    return float(result)


def scores(prob):
    p = prob / prob.sum()
    work = np.array([1, 0, -1]) / law.STRENGTH
    phase = strict.X
    return np.array(
        [
            np.einsum("ijkl,k,j->", p, phase, work),
            np.einsum("ijkl,i,l->", p, work, phase),
            np.einsum("ijkl,k,l->", p, phase, phase),
        ]
    )


def terminal(sim, edge):
    op = event(sim, WRITER, 0)
    branches, row = pair_branches(sim, op)
    assert row["outcome"] == "strict"
    assert row["before"]["load"] == [2, 0] and row["after"]["load"] == [1, 1]
    assert row["before"]["reserve2"] == [7, 7]
    assert row["after"]["reserve2"] == [8 + 2 * edge] * 2
    assert row["before"]["electric"] == [edge] and row["after"]["electric"] == [
        edge - 1
    ]
    pair = np.kron(*sim.hands[:2])
    table = strict.distribution(branches, [pair])
    strict.direct(sim, op, table)
    erased = strict.distribution(branches, [law.STRICT_SIGN @ pair])
    # Compensate the final link before the swap. This is a control on the
    # recorded branch, not a change to the matched probe preparation.
    link = np.diag(np.exp(1j * edge * np.array([1 / 9] * 3 + [-1 / 6] * 2)))
    compensated = np.kron(link.conj().T, link)
    unlinked = strict.distribution(branches, [compensated @ pair])
    reversed_link = strict.distribution(branches, [compensated @ compensated @ pair])
    # Dephase the two incoming probes independently. Block projections
    # commute with all readiness filters and the preceding blank turns.
    blocks = (EYE - law.DOUBLET, law.DOUBLET)
    mixed = strict.distribution(
        branches, [np.kron(a, b) @ pair for a in blocks for b in blocks]
    )
    pooled = table.sum(axis=(2, 3))
    check(table[:, :, [0, 3]][:, :, :, [0, 3]].sum(axis=(2, 3)), pooled)
    for control in (erased, mixed, unlinked, reversed_link):
        check(control.sum(axis=(2, 3)), pooled)
    c0, c1, xx = scores(table)
    check([c0, c1], [ETA * cos(edge * THETA), ETA * sin(edge * THETA)])
    check(xx, c0 * c1)
    check(atan2(c1, c0), edge * THETA)
    check(scores(erased), [0, 0, xx])
    check(scores(mixed), 0)
    check(scores(unlinked), [ETA, 0, 0])
    check(scores(reversed_link), [c0, -c1, -xx])
    assert abs(c0) + abs(c1) >= ETA - 1e-12
    if edge:
        assert abs(c0) + abs(c1) > ETA + 0.17
    return table, dict(
        edge=edge,
        after=edge - 1,
        release=1 + 2 * edge,
        c0=float(c0),
        c1=float(c1),
        xx=float(xx),
        angle=float(atan2(c1, c0)),
        witness=float(abs(c0) + abs(c1)),
        link_removed=scores(unlinked).tolist(),
        link_reversed=scores(reversed_link).tolist(),
        sign_removed=scores(erased).tolist(),
        dephased=scores(mixed).tolist(),
    )


def compare(sim, edge):
    records = []
    representative = None
    prefix = 0.0
    for tags, weights, written in write(sim, edge):
        assert written.reserve2[:2].tolist() == [7, 7]
        mass = 0.0
        for order in ORDERS:
            fresh = deepcopy(written)
            weight = address(fresh, order) * sum(map(sum, weights))
            for source in order:
                weight *= arrive(fresh, source)
            mass += weight
            if representative is None:
                representative = fresh
            for h in WRITER:
                check(abs(np.vdot(fresh.hands[h], representative.hands[h])), 1)
                filt = fresh.readiness_amplitudes(fresh.store_levels(h))[1][0]
                turned = turn(fresh, h, WRITER, 0) @ (filt * fresh.hands[h])
                check(abs(np.vdot(turned, target(1 - h))), np.linalg.norm(turned))
        records.append(dict(tags=tags, writer_mass=weights, before_reply=mass))
        prefix += mass
    table, data = terminal(representative, edge)
    matched = float(prefix * table.sum())
    assert 0 < matched < 1
    data.update(
        probability=matched,
        per_opening=(matched * scores(table)).tolist(),
        orders=[dict(first=order[0], address=address(sim, order)) for order in ORDERS],
        first=records,
    )
    return data, table.sum(axis=(2, 3)) / table.sum()


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and law.STRENGTH == 0.6
    graph = law.graph()
    rows = []
    blank = opening(graph, 0)
    for edge in (0, 1, -1):
        sim = opening(graph, edge)
        check(sim.hands, blank.hands)
        result, work = compare(sim, edge)
        if edge == 0:
            baseline = work
        else:
            check(work, baseline)
        rows.append(result)
    check(rows[1]["probability"], rows[2]["probability"])
    return dict(visibility=ETA, angle=THETA, rows=rows)


def verify():
    data = collect()
    saved = json.loads(RECEIPT.read_text())
    if not same(data, saved):
        raise ValueError("Second strict phase comparison changed")
    for row, recorded in zip(data["rows"], saved["rows"], strict=True):
        check(row["probability"] / recorded["probability"], 1)
        for key in ("probability", "per_opening"):
            np.testing.assert_allclose(row[key], recorded[key], rtol=1e-10, atol=1e-18)
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
