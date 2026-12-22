"""Two joint phase comparisons at a second strict contact."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, WORK, event, pair_branches
from ..receipts import same
from . import strict, work_phase
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ROOTS = (1, 1j, -1, -1j)
HELD = (3 + 4j) / 5
UNIT = np.eye(5, dtype=complex)
X = strict.X


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=2e-12, atol=2e-13)


def opening(graph, field, probe, price):
    loads = np.ones(20, int)
    loads[[0, 1, 6, 5]] += [-field, field, probe, -probe]
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    if field == 0:
        sim.reserve2[:2] = 7
    sim.reserve2[[5, 6]] = price
    sim.hands[:] = UNIT[4]
    sim.hands[[5, 6]] = (UNIT[0] + UNIT[3]) / np.sqrt(2)
    sim.energy2 = sim.total()
    sim.check()
    return sim


def lottery(sim):
    """Both orders for the middle contacts."""

    def rate(*pending):
        return 6.5 / (600 * float(touch(sim, set(pending))))

    return rate(0, 1, 5, 6) ** 2 * (rate(0, 1, 5) + rate(0, 1, 6)) * rate(0, 1)


def source(sim, field):
    """Sum first answers weighted by readiness at both later arrivals."""
    op = event(sim, (0, 1), 0)
    if field:
        ops, _ = pair_branches(sim, op)
        table = strict.distribution(ops, [np.kron(*sim.hands[:2])])
        strict.direct(sim, op, table)
    rec, replies = sim.compare(op, Branch((0, 0)))
    assert rec["outcome"] == ("strict" if field else "quiet")
    assert rec["after"]["electric"] == [field] and rec["after"]["reserve2"] == [7, 7]
    first = np.prod([a["probabilities"][0] for a in replies[:2]])
    ready = sim.readiness_amplitudes(sim.store_levels(0))[0]
    if not field:
        return first * ready[4] ** 2
    check(table.sum(), first)
    p, q = [abs(law.basis(h).T) ** 2 @ ready for h in (0, 1)]
    return p @ table.sum(axis=(0, 1)) @ q


def enter(sim, probe, reverse):
    """Signed probes carry their own rays regardless of the singles' outcomes."""
    score = 1.0
    for h in (1, 0) if reverse else (0, 1):
        peer = 6 - h
        op = event(sim, (h, peer), int((1 - 2 * h) * probe == 1))
        ops, _ = pair_branches(sim, op)
        ray = np.kron(sim.hands[h], sim.hands[peer])
        rec, ans = sim.compare(op, Branch((0, 0)))
        assert rec["outcome"] == "odd"
        score *= ans[1]["probabilities"][0]
        total = 0
        for key, k in ops.items():
            if key[:2] != (0, 0):
                continue
            out = (k @ ray).reshape(5, 5)
            projected = np.outer(sim.hands[h], sim.hands[h].conj() @ out)
            check(out, projected)
            total += np.linalg.norm(out) ** 2
        check(total, np.prod([a["probabilities"][0] for a in ans[:2]]))
    assert list(sim.load[:2]) == [1 + probe, 1 - probe]
    return score


def arrive(graph, field, probe, price):
    sim = opening(graph, field, probe, price)
    early = lottery(sim) * source(sim, field)
    other = deepcopy(sim)
    approach = enter(sim, probe, False)
    check(approach, enter(other, probe, True))
    for h in (0, 1):
        check(abs(np.vdot(sim.hands[h], other.hands[h])), 1)
    assert np.array_equal(sim.reserve2, other.reserve2)
    assert np.array_equal(sim.electric, other.electric)
    assert list(sim.reserve2[:2]) == [price - 1] * 2
    return sim, early * approach


def contrast(table):
    return float(X @ table.sum(axis=(0, 1)) @ X)


def kernel(sim, op):
    ops, rec = pair_branches(sim, op)
    left, right = sim.actors(op)
    assert rec["outcome"] == "strict"
    projected = np.zeros((3, 3, 5, 5, 25), complex)
    for key, k in ops.items():
        if key[:2] == (0, 0):
            a, b, x, y = key[2:]
            bra = np.kron(law.basis(left)[:, x], law.basis(right)[:, y]).conj()
            projected[a, b, x, y] = bra @ k
    return projected


def evaluate(sim, op, mat, u, z, w, direct, rotated):
    # These phases commute through all probe operations before the final meeting.
    s = deepcopy(sim)
    left, right = s.actors(op)
    assert rotated in (left, right)
    other = left if rotated == right else right
    s.hands[rotated, 3:] *= u * z
    s.hands[other, 3:] *= w
    pair = np.kron(s.hands[left], s.hands[right])
    raw = abs(mat @ pair) ** 2
    removed = abs(mat @ (law.STRICT_SIGN @ pair)) ** 2
    if direct:
        strict.direct(s, op, raw)
    check(raw.sum(), removed.sum())
    return raw, removed


def decompose(sim, op, rotated):
    mat = kernel(sim, op)
    quiet = np.mean(
        [
            evaluate(sim, op, mat, 1, z, w, False, rotated)[0]
            for z, w in product(ROOTS, repeat=2)
        ],
        axis=0,
    )
    prob = quiet.sum()
    quiet /= prob
    check(contrast(quiet), 0)
    c = np.array([a[0, 0] * a[3, 3] for a in WORK])
    scale = c / c.sum()
    slope = np.einsum("i,j,x,y->ijxy", scale, scale, X, X) / 4
    scores = {}
    for name, sign in (("same", 1), ("opposite", -1)):
        out = []
        for u in (1, 1j, HELD):
            table = []
            for z in ROOTS:
                w = z if sign == 1 else z.conjugate()
                pair = evaluate(sim, op, mat, u, z, w, u == HELD and z == 1j, rotated)
                check([p.sum() for p in pair], prob)
                table.append(pair)
            native, deleted = np.mean(table, axis=0) / prob
            v = contrast(native)
            check(native, quiet + v * slope)
            check(deleted, quiet + sign * v * slope)
            out.append(v)
        scores[name] = out
    return prob, scores, quiet


def study(graph, field, probe, price, bit):
    sim, before = arrive(graph, field, probe, price)
    op = event(sim, (0, 1), bit)
    rec = deepcopy(sim).apply(op)
    if rec["outcome"] == "insufficient_reserve":
        assert price == 7 and field == -probe
        blocked, _ = sim.compare(op, Branch((0, 0)))
        assert blocked["before"] == blocked["after"]
        return None, None
    assert rec["outcome"] == "strict"
    assert rec["after"]["electric"] == [field - probe]
    credit = (sum(rec["after"]["reserve2"]) - sum(rec["before"]["reserve2"])) / 2
    assert credit == 1 + 2 * field * probe
    prob, stats, q = decompose(sim, op, rotated=1)
    return dict(
        source=field,
        probe=probe,
        price=price / 2,
        bit=bit,
        credit=int(credit),
        match=float(before * prob),
        **stats,
    ), q


def collect(angle=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if angle is None:
        angle = work_phase.verify()["unit_angle"]
    graph = law.graph()
    rows = []
    blocked = 0
    for t, price, bit in product((1, -1), (7, 8), (0, 1)):
        ref, base = study(graph, 0, t, price, bit)
        rows.append(ref)
        for e in (1, -1):
            case, q = study(graph, e, t, price, bit)
            if case is None:
                blocked += 1
                continue
            check(q, base)
            inferred = (case["credit"] - 1) / (2 * t)
            for mode in ("same", "opposite"):
                f = complex(ref[mode][0], -ref[mode][1])
                assert abs(f) > 0.1
                response = f * np.exp(2j * angle * inferred) if mode == "same" else f
                check(case[mode], [(u * response).real for u in (1, 1j, HELD)])
            rows.append(case)
    assert blocked == 4 and len(rows) == 20
    return dict(angle=angle, blocked=blocked, rows=rows)


def verify(angle=None):
    result = collect(angle)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Second strict joint phase changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
