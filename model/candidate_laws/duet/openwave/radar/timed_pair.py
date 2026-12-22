"""Timing the first full unit of work from 0–4 and 2–3 on a common face."""

from collections import Counter
from itertools import combinations_with_replacement, product
import json

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches
from ..face_signal.rates import settings
from ..flight import race
from ..flight.read import GRAPH, meter, turn
from . import tetrahedron

SLOTS = Counter(settings())
END = (3, 4)
ID = np.kron(race.IDENTITY, race.IDENTITY)
IDENTITY = np.eye(100)
STOCK = list(combinations_with_replacement(range(20), 2))
START = STOCK.index(END)


def opening(s, inputs, last):
    """Match the two launch moves in either order, followed by the strict contact."""
    loads = np.ones(20, int)
    loads[0] += s
    loads[2] -= s
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.reserve2[:] = 6
    sim.reserve2[[0, 2, 3, 4]] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    tag_weight = 1
    for i, (a, b) in enumerate(((0, 4), (2, 3))):
        op = event(sim, (a, b), int((s if i == 0 else -s) < 0))
        u = turn(int(sim.mesh.port[op.index]), 2 * op.choice - 1)
        target = np.eye(5)[inputs[i]]
        sim.hands[a] = u.conj().T @ target
        row, read = sim.compare(op, Branch((0, 0, 0, 4)))
        assert row["outcome"] == "odd" and read[-1]["answer"] == 4
        tetrahedron.check(abs(np.vdot(sim.hands[b], target)), 1)
        tag_weight *= read[-1]["probabilities"][4]
    assert np.all(sim.reserve2 == 6)
    op = event(sim, END, last)
    hist = np.zeros((2, 2))
    v = np.kron(*sim.hands[list(END)])
    for key, k in pair_branches(sim, op)[0].items():
        if key[:2] == (0, 0):
            hist[int(key[-2] == 4), int(key[-1] == 4)] += np.linalg.norm(k @ v) ** 2
    tetrahedron.check(hist.sum(), np.exp((law.GAMMA - 3) / 8))
    hist /= hist.sum()
    row, _ = sim.compare(op, Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    assert tuple(sim.reserve2[list(END)]) == (7, 7) and sim.reserve2.sum() == 122
    assert np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2).tolist() == [0]
    assert {
        i for i in range(20) if i not in END and abs(sim.hands[i, :3]).max() > 1e-10
    } == set()
    return hist, tag_weight


def sources():
    cases = []
    tags = []
    for s, last in product((-1, 1), (0, 1)):
        group = []
        for a, b in product((3, 4), repeat=2):
            hist, f = opening(s, (a, b), last)
            tags.append(f)
            unit = (2 + np.sqrt(3)) / 4
            aa, bb = [unit if i == 4 else 1 - unit for i in (a, b)]
            tetrahedron.check(hist, np.outer([1 - aa, aa], [1 - bb, bb]))
            group.append(hist)
        cases.append([(group[0] + group[3]) / 2, (group[1] + group[2]) / 2])
    tetrahedron.check(cases, np.broadcast_to(cases[0], np.shape(cases)))
    tetrahedron.check(tags, tags[0])

    def touch(pending):
        return sum(
            w for op, w in SLOTS.items() if pending.intersection(GRAPH.actors(op))
        )

    first = touch({0, 2, 3, 4})
    second = [touch({a, 3, 4}) for a in (0, 2)]
    last = touch({3, 4})
    address = 13 / first * sum(13 / x for x in second) * 26 / last
    p = np.exp((law.GAMMA - 3) / 16)
    q = np.exp((law.GAMMA - 3.5) / 16)
    probs = np.array(cases[0])
    sector = np.array([[0.5, 0.5], [0, 1]])
    return sector.T @ probs @ sector, dict(
        slots=[first, *second, last],
        probability=float(address * p**2 * q**4 * tags[0]),
        first_tag_product=float(tags[0]),
    )


def walk(points, first):
    """1200 times the first-step equations, two variable endpoint effects per stock."""
    n = len(points)
    index = {p: i for i, p in enumerate(points)}
    stock = np.array([np.bincount(p, minlength=20) for p in points])
    yes, no = [
        race.pullback(np.array([meter(i + 6, r) for i in range(3)]))
        for r in (True, False)
    ]
    prob = np.exp(law.BETA * (law.GAMMA - 3 - stock / 2))
    local = np.zeros((n, 100, 100), complex)
    reward = np.zeros((n, 100), complex)
    jumps = []
    diag = np.arange(100)
    for op, w in SLOTS.items():
        actors = GRAPH.actors(op)
        if not set(END).intersection(actors) and op.kind != "reserve":
            continue
        single = np.prod(prob[:, [i for i in actors if i not in END]], axis=1)

        def diag_map(kernel):
            a, b = [
                kernel[stock[:, i]] if i in actors else np.ones((n, 10)) for i in END
            ]
            return (a[:, :, None] * b[:, None, :]).reshape(n, 100)

        approve = w * single[:, None] * diag_map(yes)
        if op.kind == "face" and op.index == 0:
            reward += approve * ID
            if first:
                local[:, diag, diag] += w
                continue
            local[:, diag, diag] += approve
        local[:, diag, diag] += w * (1 - diag_map(yes + no))
        if op.kind == "load":
            p = int(GRAPH.mesh.port[op.index])
            rotations = [
                race.conjugate(turn(p, (2 * op.choice - 1) * (1 - 2 * actors.index(i))))
                if i in actors
                else race.ONE
                for i in END
            ]
            delta = IDENTITY - np.kron(*rotations)
            local += approve[:, :, None] * delta
        elif op.kind == "reserve":
            a, b = actors[op.choice], actors[1 - op.choice]
            rows = np.flatnonzero(stock[:, a])
            dest = []
            for i in rows:
                t = list(points[i])
                t.remove(a)
                dest.append(index[tuple(sorted(t + [b]))] if n > 1 else -1)
            if len(rows):
                local[rows[:, None], diag, diag] += approve[rows]
                jumps.append((rows, np.array(dest), approve[rows]))
    return local, tuple(np.concatenate(q) for q in zip(*jumps, strict=True)), reward


def read(v):
    # On a T branch the ray after the terminal sharp tag is e0.
    indices = np.array([0, 9, 90, 99])
    z = v[indices].reshape(2, 2)
    assert abs(z.imag).max() < 1e-11
    return z.real


def solve(mode, certify=False):
    contest = mode == "race"
    first = mode == "first"
    points = [END] if contest else STOCK
    a, (src, dst, w), reward = walk(points, first)
    if mode == "count":
        reward = np.broadcast_to(25 * ID, reward.shape)
    if mode == "ticks":
        p = [np.exp((law.GAMMA - 3 - 0.5 * p.count(1)) / 16) for p in points]
        reward = 25 * np.array(p)[:, None] * ID
    if contest:
        v = np.linalg.solve(a[0], reward[0])
        return read(v), v[None, :]
    inv = np.linalg.inv(a)
    v = np.zeros_like(reward)
    for _ in range(110):
        b = reward.copy().astype(complex)
        np.add.at(b, src, w * v[dst])
        diff = np.einsum("ijk,ik->ij", a, v) - b
        err = 9 * np.max(abs(diff)) / (25 / np.e)
        if err < 1e-10:
            return read(v[START]), v if certify else float(err)
        v = np.einsum("ijk,ik->ij", inv, b)
    raise AssertionError(err)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    weights, prefix = sources()
    result = {}
    for mode in ("race", "first", "count", "ticks"):
        readings, check = solve(mode)
        rates = np.einsum("ijk,jk->i", weights, readings)
        result[mode] = dict(
            responses=readings.tolist(),
            rates=rates.tolist(),
            delta=float(rates[0] - rates[1]),
            residual_estimate=None if mode == "race" else check,
        )
    return dict(prefix=prefix, weights=weights.tolist(), results=result)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
