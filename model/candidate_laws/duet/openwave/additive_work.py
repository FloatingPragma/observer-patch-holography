"""Which additive work accounts survive every addressed Duet comparison?"""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import current
from .loop import move
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
SIGNS = (-1, 1)
PORTS = (0, 1, 5)


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-12)


def commutant(mesh):
    """Check the exact geometric witness used in the proof on every home."""
    turns, _, _, _ = current.frame()
    for site in range(20):
        incident = mesh.port[np.any(mesh.pair == site, axis=1)]
        assert tuple(sorted(incident)) == PORTS
    block = {}
    for size, start, sign in [(3, 0, 1), (2, 3, -1)]:
        projectors = []
        for port in PORTS:
            u = current.as_complex(turns[port, 1])[start : start + size, start : start + size]
            p = (u - np.eye(size)) / np.expm1(1j * sign * pi / 6)
            check(p, p.conj().T)
            check(p @ p, p)
            check(np.trace(p), 1)
            projectors.append(p)
        overlap = ((1 + sign / sqrt(5)) / 2) ** (size - 1)
        for i in range(3):
            check(np.trace(projectors[i] @ projectors[(i + 1) % 3]), overlap)
        det = float(np.linalg.det(sum(projectors)).real)
        if size == 3:
            check(det, (1 - 1 / sqrt(5)) * (0.3 - 0.5 / sqrt(5)))
        else:
            check(det, 3 * (1 - overlap))
        assert det > 0.04 and overlap > 0
        block[str(size)] = dict(overlap=overlap, determinant=det)
    return block


def rotated(graph, i, j, sign, bright):
    """A change of orientation with identical launch probabilities and ledger."""
    loads = np.ones(20, int)
    loads[i] += sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    op = move(sim, i, j, sign)
    port = int(sim.mesh.port[op.index])
    turn = law.pulse(port, sign * pi / 6)
    x, y = turn[0, 1:3]
    amplitude = abs(x) ** 2 + abs(y) ** 2
    if port == 1:
        check(amplitude, 0)
        vector = np.eye(2)[int(bright)]
    else:
        check(amplitude, (2 - sqrt(3)) * 6 / 25)
        vector = np.conj([x, y]) if bright else np.array([-y, x])
    sim.hands[j] = 0
    sim.hands[j, 1:3] = vector / np.linalg.norm(vector)
    operators, row = pair_branches(sim, op)
    assert row["outcome"] == "odd"
    assert row["after"]["reserve2"] == [6, 6]
    axis = int(i > j)
    z = np.kron(*sim.hands[list(sim.actors(op))])
    prob = 0.0
    fine = np.zeros(5)
    for key, k in operators.items():
        if key[:2] == (0, 0):
            mass = np.linalg.norm(k @ z) ** 2
            prob += mass
            fine[key[-1]] += mass
    fine /= prob
    check(fine[0] + fine[3], amplitude * bright)
    # Cross-check live movement and the distribution of the work meter.
    key = Branch((0, 0))
    record, read = sim.compare(op, key)
    assert record["outcome"] == "odd" and sim.load[j] == sign + 1
    assert read[-1]["home"] == i and read[-1]["analyser"] == "native"
    check(prob, read[0]["probabilities"][0] * read[1]["probabilities"][0])
    check(read[1 - axis]["probabilities"][0], exp(-2.5 / 16))
    hit = float(fine[0] + fine[3])
    check(read[2]["probabilities"][0], (1 - law.STRENGTH) / 3 + law.STRENGTH * hit)
    # On the next question the tag already specifies the new single's ray.
    # Replay the readiness meter on each of its five possible inputs.
    rates = []
    for ray in law.basis(i).T:
        trial = deepcopy(sim)
        trial.hands[i] = ray
        _, replies = trial.compare(event(trial, sorted((i, j)), 0, "reserve"), Branch((0, 0)))
        rates.append(replies[axis]["probabilities"][0])
    ready = float(fine @ rates)
    check(ready, exp(-2 / 16) * (1 - hit) + hit * (exp(-3 / 16) + exp((law.GAMMA - 3) / 16)) / 2)
    offer = float(Fraction(13, 1200) / touch(sim, {i, j}))
    return dict(
        launch=float(offer * prob),
        work_ground=float(read[2]["probabilities"][0]),
        tags_0_or_3=hit,
        upper_after=float((fine[0] + fine[3]) / 2 + fine[4]),
        ready_next=ready,
    )


def contacts(graph):
    """Integer coefficient rows from observed changes, with no fitted edge function."""
    mesh, div, cycles = graph
    people = [(h, s) for h, s in product(range(20), SIGNS)]
    links = [(k, e) for k, e in product(range(30), (-2, -1, 1, 2))]
    dim = 1 + len(people) + len(links)
    basis = np.zeros((21, dim), int)
    basis[0, 0] = 1
    for i, (h, s) in enumerate(people, 1):
        basis[0, i] = 1
        basis[h + 1, i] = s
    for i, (k, e) in enumerate(links, 1 + len(people)):
        basis[0, i] = e * e
        basis[1:, i] = -div[:, k] * e

    def bill(active):
        return np.array(
            [int(active.reserve2.sum()) // 2]
            + [int(active.load[h] == 1 + s) for h, s in people]
            + [int(active.electric[k] == e) for k, e in links]
        )

    def opening(a, b, s, t=0):
        load = np.ones(20, int)
        load[a] += s
        load[b] += t
        return law.ExponentialRepair(load, *graph)

    rows = []

    def record(sim, op, kind):
        before = bill(sim)
        outcome = sim.apply(op)
        assert outcome["outcome"] == kind
        assert sim.reserve2.sum() % 2 == 0 and abs(sim.electric).max() <= 2
        rows.append(bill(sim) - before)

    for k, (a, b) in enumerate(mesh.pair.tolist()):
        face = np.flatnonzero(cycles[:, np.flatnonzero(cycles[k])[0]])
        for s in SIGNS:
            for i, j in ((a, b), (b, a)):
                sim = opening(i, j, s)
                record(sim, move(sim, i, j, s), "odd")
            sim = opening(a, b, s, -s)
            record(sim, event(sim, (a, b), 0), "strict")
            # Reach e=±1 at the original holder by a five-step circuit.
            sim = opening(a, b, s)
            route = [a, b]
            while len(route) < 6:
                prior, now = route[-2:]
                nxt = [
                    int(u) for h in face if now in mesh.pair[h]
                    for u in mesh.pair[h] if u != now and u != prior
                ]
                assert len(nxt) == 1
                route.append(nxt[0])
            assert route[-1] == a and len(set(route)) == 5
            for u, v in zip(route[:-1], route[1:], strict=True):
                assert sim.apply(move(sim, u, v, s))["outcome"] == "odd"
            assert sim.electric[k] == -s
            record(sim, move(sim, a, b, s), "odd")
            assert sim.electric[k] == -2 * s
    matrix = np.array(rows)
    assert matrix.shape == (240, 161) and not np.any(matrix @ basis.T)
    # A rank over a prime gives a lower bound over the reals. The 21
    # independent null vectors above give the matching upper bound.
    rank = rank_mod(matrix)
    assert rank_mod(basis) == 21 and rank == dim - 21
    # Double the charge-pair energy, omit direction compensation, or hide
    # extra energy on the second crossing. All three change tested bills.
    double_cost, local_only, second_pass = basis[[0, 1, 0]]
    double_cost[1:41] *= 2
    local_only[41:] = 0
    second_pass[44::4] += 1
    faults = []
    for fault in (double_cost, local_only, second_pass):
        failures = int(np.count_nonzero(matrix @ fault))
        assert failures > 0
        faults.append(failures)
    return dict(contacts=len(rows), columns=dim, rank=rank, nullity=dim - rank, altered_bills=faults)


def rank_mod(matrix):
    a = matrix.copy() % 101
    r = 0
    for col in range(a.shape[1]):
        hits = np.flatnonzero(a[r:, col])
        if not len(hits):
            continue
        pivot = r + int(hits[0])
        a[[r, pivot]] = a[[pivot, r]]
        a[r] = a[r] * pow(int(a[r, col]), -1, 101) % 101
        a[r + 1 :] = (a[r + 1 :] - a[r + 1 :, col, None] * a[r]) % 101
        r += 1
    return r


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    spans = commutant(graph[0])
    cases = []
    for i, j in ((0, 6), (0, 1), (0, 4), (6, 0)):
        for sign in SIGNS:
            bright, dark = [rotated(graph, i, j, sign, on) for on in (True, False)]
            check(bright["launch"], dark["launch"])
            check(dark["upper_after"], 0)
            if j == 1:
                assert same(bright, dark)
            else:
                assert bright["upper_after"] > 0.032
                assert bright["ready_next"] - dark["ready_next"] > 0.001
            cases.append(dict(sender=i, peer=j, sign=sign, bright=bright, dark=dark))
    return dict(blocks=spans, comparisons=cases, linear_system=contacts(graph))


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Additive work comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
