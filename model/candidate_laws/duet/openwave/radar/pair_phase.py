"""Compare the two crossing responses in one strict pair on a common tick."""

from copy import deepcopy
from functools import cache
from itertools import pairwise, product
import json
from math import log, prod

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from .. import second_phase, strict
from . import bill, generate, relative

THETA = 5 / 18
ROUTE = (
    *pairwise((11, 16, 6, 0, 1, 5, 15)),
    *pairwise((12, 11, 16, 6, 0, 1, 5)),
    (15, 6),
    (5, 15),
)
CLOCK = law.Opportunity("face", 2, 0)
SIGNS = (1, -1)
TOLERANCE = 2e-4


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-12, rtol=0)


def opening(graph, s, t):
    """The circuits of BILL with an opposite passenger at 12 from the outset."""
    loads = np.ones(20, int)
    loads[[4, 7, 14, 13, 11, 12]] += [1, -1, s, -s, t, -t]
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[[11, 12]] = 23
    sim.energy2 = sim.total()
    sim.check()
    sim.hands[:] = np.eye(5)[4]
    for h in (11, 12):
        sim.hands[h] = law.basis(h)[:, 0]
    for route, other in zip(bill.CIRCUITS, (7, 13), strict=True):
        for _ in range(2):
            for h, j in pairwise(route):
                move(sim, h, j)
        op = event(sim, sorted((route[0], other)), 0)
        rec, _ = sim.compare(op, Branch([0, 0, 0, 0, 4, 4]))
        assert rec["outcome"] == "strict"
    assert sim.actors(CLOCK) == (7, 11, 12, 16, 17)
    assert np.array_equal(np.flatnonzero(sim.load != 1), [11, 12])
    return sim


def move(sim, h, j):
    """Require tag 4, sum the three work answers on a pure upper single."""
    assert sim.load[h] != 1 and sim.load[j] == 1
    close(np.linalg.norm(sim.hands[j, :3]), 0)
    choice = int((h > j) != (sim.load[h] == 0))
    op = event(sim, sorted((h, j)), choice)
    rec, answers = sim.compare(op, Branch([0, 0, 0, 4]))
    assert rec["outcome"] == "odd" and sim.load[h] == 1
    assert answers[-1]["kind"] == "phase" and answers[-1]["home"] == h
    weight = prod(a["probabilities"][0] for a in answers[:2]) * answers[-1]["probabilities"][4]
    return op, rec, weight


@cache
def addresses(questions):
    """All interleavings respecting each home list, after the supplied writing."""
    slots, actors, _, _ = generate.table()
    homes = [set(actors[slots.index(op)]) - {20} for op in questions]
    counts = [slots.count(op) for op in questions]
    prior = [sum(1 << j for j in range(i) if homes[j] & h) for i, h in enumerate(homes)]

    @cache
    def visit(mask):
        if not mask:
            return 1.0
        pending = [i for i in range(len(questions)) if mask & (1 << i)]
        union = set().union(*(homes[i] for i in pending))
        touched = int(np.isin(actors, list(union)).any(axis=1).sum())
        return (
            sum(counts[i] * visit(mask ^ (1 << i)) for i in pending if not mask & prior[i])
            / touched
        )

    return visit((1 << len(questions)) - 1)


def pooled(table):
    # Keep both work labels and identify 0 with 3 at both phase readers.
    merge = np.eye(5)[[0, 1, 2, 0, 4]]
    return merge.T @ table @ merge


def terminal(sim, op, s, t, direct):
    """All work and phase answers, with two controls on the writer phase."""
    mat = second_phase.kernel(sim, op)
    a, b = sim.hands[[6, 15]]

    def table(turn_a, turn_b):
        x, y = a.copy(), b.copy()
        x[3:] *= np.exp(1j * turn_a)
        y[3:] *= np.exp(1j * turn_b)
        return abs(mat @ np.kron(x, y)) ** 2

    native = table(0, 0)
    if direct:
        _, _, after = strict.direct(sim, op, native)
        assert np.all(after.load == 1)
    # Each travelling upper block received exp(2 i s theta) from the writer.
    # Change just that factor, commuting the correction to the terminal input.
    shift = -2 * s * THETA
    odd = table((1 - t) * shift, (1 + t) * shift)
    erased = table(shift, shift)
    approval = native.sum()
    assert approval > 0
    for control in (odd, erased):
        close(pooled(native), pooled(control))
    contrasts = [second_phase.contrast(tab / approval) for tab in (native, odd, erased)]
    # Independent factorization of the native product into the two Y responses.
    turn = law.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * np.pi / 6)
    seam = sim.electric[op.index]
    eta = (2 + 2 * np.sqrt(22)) / 15

    def arm(h, u, link, axis):
        _, (ready, _) = sim.readiness_amplitudes(sim.store_levels(h))
        v = u @ (ready * sim.hands[h])
        v /= np.linalg.norm(v)
        return 2 * eta * np.conj(axis * v[0]) * v[3] * np.exp(1j * link)

    left = arm(6, turn, -seam * THETA, 1j)
    right = arm(15, turn.conj().T, seam * THETA, 1)
    close(contrasts[0], left.imag * right.imag)
    return float(approval), contrasts, pooled(native / approval)


def trial(initial, s, t, bit, k, ell):
    sim = deepcopy(initial)
    mask = [1, 1 - k, 1 - ell, 1, 1]
    rec, replies = sim.compare(CLOCK, Branch(mask))
    assert rec["outcome"] == "waiting"
    mass = prod(a["probabilities"][j] for a, j in zip(replies, mask, strict=True))
    questions = [CLOCK]
    rates, costs = [], []
    for h, j in ROUTE:
        op, rec, weight = move(sim, h, j)
        questions.append(op)
        mass *= weight
        if h == 5:
            assert j == 15
            rates.append(float(bill.observed(deepcopy(sim), 15)))
            diff = sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"])
            assert diff % 2 == 0
            costs.append(diff // 2)
    assert costs == [1 + 4 * s * t, -1 - 4 * s * t]
    assert list(sim.load[[6, 15]]) == [1 + t, 1 - t]
    op = event(sim, (6, 15), bit)
    approval, scores, merged = terminal(sim, op, s, t, k == ell == 0)
    mass *= addresses((*questions, op)) * approval
    assert mass > 0
    return float(mass), rates, costs, scores, merged


def witness(y):
    a, b = (float(np.linalg.det(table)) for table in (y[:, :, 0], y[:, 0, :]))
    base = float(np.prod(y[:, 0, 0]))
    close(np.linalg.det(y), 0)
    return dict(contrast=y.tolist(), lead=a, rear=b, base=base, witness=a * b * base)


def panel(initial, t, bit):
    mass = np.zeros((2, 2, 2))
    scores = np.zeros((3, 2, 2, 2))
    rates = np.zeros((2, 2, 2, 2))
    prices = []
    merged = {}
    for i, k, ell in product(range(2), repeat=3):
        s = SIGNS[i]
        m, r, c, y, pool = trial(initial[s], s, t, bit, k, ell)
        mass[i, k, ell], scores[:, i, k, ell], rates[i, k, ell] = m, y, r
        if i:
            close(merged[k, ell], pool)
        else:
            merged[k, ell] = pool
        if k == ell == 0:
            prices.append(c)
    neutral = [relative.price_free(initial[s], 9) for s in SIGNS]
    close(*neutral)
    r0, r1, r2 = neutral[0]
    scale = log(r2 / r1) - 3 * log(r1 / r0)
    charges = 10 * np.log(rates[0] / rates[1]) / scale
    close(charges, np.broadcast_to([t, -t], charges.shape))
    native, odd, erased = map(witness, scores)
    assert native["witness"] > 0 and odd["witness"] < 0
    close(scores[2, 0], scores[2, 1])
    for result in (native, odd):
        y = np.asarray(result["contrast"])
        bound = 4 * abs(y).max() * TOLERANCE + 2 * TOLERANCE**2
        assert min(abs(result["lead"]), abs(result["rear"])) > bound
        assert np.min(abs(y[:, 0, 0])) > TOLERANCE
    return dict(
        lead_sign=t,
        setting=bit,
        costs=prices,
        neutral=neutral[0],
        ready=rates.tolist(),
        charge=charges.tolist(),
        chance=mass.tolist(),
        native=native,
        odd=odd,
        erased=erased,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    rows = []
    for t in SIGNS:
        initial = {s: opening(graph, s, t) for s in SIGNS}
        for bit in (0, 1):
            rows.append(panel(initial, t, bit))
    return dict(writer_order=list(SIGNS), tolerance=TOLERANCE, rows=rows)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
