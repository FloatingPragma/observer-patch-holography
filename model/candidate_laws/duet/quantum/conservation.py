"""Local checks for the additive conservation result in CONSERVATION.md."""

from copy import deepcopy
from itertools import product
from math import pi

import numpy as np

from .. import candidate as d
from .instrument import Branch, pair_branches


def ledger_rows(graph):
    """Rows compare the same local table before and after each exchange."""
    mesh, divergence, _ = graph
    floor, top = 6, 10
    cols = 20 * 3 * 5 + 30 * 2
    # Use the actual ledger differences for three types of legal appointment.
    # Initial edges are blank. Each trial is the first question at both ends.
    rows = []

    def term(home, load, reserve):
        assert floor <= reserve <= top and 0 <= load <= 2
        return (3 * home + load) * 5 + reserve - floor

    def add(edge, kind, bit, x, y, m, n):
        a, b = mesh.pair[edge]
        start = np.ones(20, int)
        start[[a, b]] = [x, y]
        law = d.ExponentialRepair(start, *graph)
        law.reserve2[[a, b]] = [m, n]
        law.hands[:] = np.eye(5)[4]
        law.energy2 = law.total()
        law.check()
        row, answers = law.compare(d.Opportunity(kind, edge, bit), Branch([0, 0]))
        assert all(r["answer"] == "ready" for r in answers[:2])
        assert all(r["probabilities"][0] > 0 for r in answers[:2])
        law.check()
        law.budget_check()
        typ = row["outcome"]
        assert typ == (
            "transferred" if kind == "reserve" else "strict" if abs(x - y) == 2 else "odd"
        )
        assert row["before"]["load"] != row["after"]["load"] or typ == "transferred"
        out = np.zeros(cols, dtype=np.int64)
        for label, s in (("after", 1), ("before", -1)):
            data = row[label]
            for i, h in enumerate([a, b]):
                out[term(h, data["load"][i], data["reserve2"][i])] += s
            e = data["electric"][0]
            assert -1 <= e <= 1
            if e:
                out[300 + 2 * edge + int(e > 0)] += s
        rows.append((typ, out, abs(x - y) == 2))

    for edge in range(30):
        for x, y, m, n in product(range(3), range(3), range(7, 11), range(6, 10)):
            add(edge, "reserve", 0, x, y, m, n)
        for x, y in product(range(3), repeat=2):
            if x != y:
                add(edge, "load", int(x < y), x, y, 9, 9)
    # Construct one basis of 41 claimed invariants in doubled units.
    basis = np.zeros((cols, 41), dtype=np.int64)
    for h, load, m in product(range(20), range(3), range(6, 11)):
        j = term(h, load, m)
        basis[j, h] = 1
        basis[j, 20 + h] = load - 1
        basis[j, 40] = m + 2 * (load - 1) ** 2
    for edge, e in product(range(30), (-1, 1)):
        j = 300 + 2 * edge + int(e > 0)
        basis[j, 20:40] = -e * divergence[:, edge]
        basis[j, 40] = 2 * e * e
    A = np.stack([r for _, r, _ in rows])
    assert np.all(A @ basis == 0)
    return A, basis, np.array([mixed for _, _, mixed in rows])


def rank(matrix, p):
    """Nonzero pivots modulo prime p give a lower bound on rational rank."""
    pivots = {}
    for source in matrix:
        row = source % p
        while len(nonzero := np.flatnonzero(row)):
            j = int(nonzero[0])
            if j not in pivots:
                pivots[j] = row * pow(int(row[j]), -1, p) % p
                break
            row = (row - row[j] * pivots[j]) % p
    return len(pivots)


def operators(graph):
    ports = (0, 1, 5)
    I = np.eye(5)
    # Quiet pulses at the three incident edges restrict all Hermitian
    # candidates. Complex rank of the full commutant system also bounds
    # dimension of its Hermitian real form.
    group = [[] for _ in range(20)]
    for edge, (a, b) in enumerate(graph[0].pair):
        for h in (a, b):
            group[h].append(int(graph[0].port[edge]))
    assert all(sorted(g) == list(ports) for g in group)
    seq = []
    for p in ports:
        U = d.pulse(p, pi / 6)
        seq.append(np.kron(U, I) - np.kron(I, U.T))
    A = np.vstack(seq)
    sv = np.linalg.svd(A, compute_uv=False)
    assert np.linalg.matrix_rank(A, tol=1e-10) == 23
    assert np.max(abs(A @ d.DOUBLET.ravel())) < 1e-12
    # Positive trace of each product measures squared overlap. Check the
    # triplet frame operator separately from its commutator test.
    P = d.ports.P[list(ports), :3, :3]
    Q = d.ports.Q[list(ports), 3:, 3:]
    for group in (P, Q):
        for tag, i in enumerate(group):
            for j in group[tag + 1 :]:
                assert 0 < np.trace(i @ j).real < 1
        assert min(np.linalg.eigvalsh(sum(group))) > 0
    return dict(
        next_singular=float(sv[-3]),
        triplet_det=float(np.linalg.det(sum(P)).real),
        doublet_det=float(np.linalg.det(sum(Q)).real),
    )


def probes(graph):
    I = np.eye(5)
    # At every receiver use an upper double and two single probes with
    # identical triplet block label. Invert the declared pre-read filters.
    report = []
    for edge, (a, b) in enumerate(graph[0].pair):
        port = graph[0].port[edge]
        for i, j in [(a, b), (b, a)]:
            weights = []
            for level in [0, 1]:
                loads = np.ones(20, int)
                loads[i] = 2
                sim = d.ExponentialRepair(loads, *graph)
                sim.reserve2.fill(9)
                sim.hands[:] = I[4]
                sim.energy2 = sim.total()
                ready = np.exp((-0.5 + 1j) * (4.5 - d.SCORES) / 16)
                v = (d.pulse(port, -pi / 6) @ I[level]) / ready
                sim.hands[j] = v / np.linalg.norm(v)
                assert np.linalg.norm(sim.hands[j, 3:]) < 1e-12
                weight = 0.0
                for idx in range(3):
                    trial = deepcopy(sim)
                    op = d.Opportunity("load", edge, int(i == b))
                    row, r = trial.compare(op, Branch([0, 0, idx]))
                    assert row["outcome"] == "odd" and trial.load[j] == 2
                    assert trial.reserve2[i] == 8 and trial.reserve2[j] == 8
                    assert r[-1]["home"] == i
                    assert np.linalg.norm(trial.hands[j, :3]) < 1e-12
                    # The doublet weight for the five native phase rays.
                    a0 = np.sum(abs(d.basis(i)[3:, :]) ** 2, axis=0)
                    weight += r[2]["probabilities"][idx] * np.dot(r[3]["probabilities"], a0)
                weights.append(float(weight))
            np.testing.assert_allclose(weights, [0.5, 0.0], atol=2e-12, rtol=0)
            report.append(weights)
    return dict(
        receiver_directions=len(report),
        worst=float(np.max(abs(np.array(report) - [0.5, 0.0]))),
    )


def carried_labels(graph):
    """Sum every answer, retaining both waits and nonmoving proposals.

    The output observable counts the doublet on a specified sign wherever
    that sign goes. With an opposite neighbour it can disappear.
    """
    identity = np.eye(5)
    upper = [np.kron(d.DOUBLET, identity), np.kron(identity, d.DOUBLET)]
    checks = 0
    worst = 0.0
    # Directly check the map on the whole two-hand space, before
    # choosing any ray or tracing the receiving single.
    for edge, (i, j) in enumerate(graph[0].pair):
        for load, strict, bit in product((0, 2), (False, True), (0, 1)):
            initial = np.ones(20, int)
            initial[[i, j]] = load, 2 - load if strict else 1
            sim = d.ExponentialRepair(initial, *graph)
            sim.reserve2[[i, j]] = 9, 10
            sim.energy2 = sim.total()
            branches, record = pair_branches(sim, d.Opportunity("load", edge, bit))
            assert record["outcome"] == ("strict" if strict else "odd")
            final = record["after"]["load"]
            after = np.zeros_like(upper[0]) if strict else upper[final.index(load)]
            mean = np.zeros((25, 25), complex)
            for key, op in branches.items():
                target = upper[0] if any(key[:2]) else after
                mean += op.conj().T @ target @ op
            expected = upper[0]
            if strict:
                # The only loss is doublet weight on joint readiness.
                ready = np.kron(*[sim.readiness_amplitudes(sim.store_levels(h))[0] for h in (i, j)])
                expected = expected @ np.diag(1 - ready)
            error = float(np.max(abs(mean - expected)))
            assert error < 2e-12
            worst = max(worst, error)
            checks += 1
    return dict(offers=checks, worst=worst)


def pump(graph):
    I = np.eye(5)
    # Reach both signs of larger edge values through actual positive words.
    # No edge, budget or hand reset between contacts.
    links = graph[0].pair.tolist()
    maximum = 0.0
    count = 0
    refused = 0
    for direction, initial in product((1, -1), (128, 131)):
        loads = np.ones(20, int)
        loads[0] = 2
        law = d.ExponentialRepair(loads, *graph)
        law.hands[:] = I[4]
        # A double pays 5 k² half units in k laps. At five laps the
        # exact starting threshold is 6 + 125. Keep the failed opening.
        law.reserve2.fill(initial)
        law.energy2 = law.total()
        ring = [0, 1, 2, 3, 4, 0][::direction]
        for lap in range(1, 6):
            for i, j in zip(ring, ring[1:]):
                edge = links.index(sorted((i, j)))
                record, _ = law.compare(d.Opportunity("load", edge, int(i > j)), Branch((0, 0)))
                if initial == 128 and lap == 5 and j == 0:
                    assert record["outcome"] == "insufficient_reserve"
                    assert record["before"] == record["after"]
                    refused += 1
                    continue
                assert record["outcome"] == "odd" and law.load[j] == 2
                assert abs(law.electric[edge]) == lap
                assert np.linalg.norm(law.hands[j, :3]) < 1e-10
                count += 1
                maximum = max(maximum, abs(int(law.electric[edge])))
                law.check()
        if initial == 131:
            assert law.reserve2[0] == 6 and law.load[0] == 2
    assert refused == 2 and count == 98
    return dict(moves=count, largest=maximum, refusals=refused)


def lottery(graph):
    """Recover one edge coefficient from total drift, with two active faces.

    Use the fourth power of the 0--1 reading as a deliberately false
    conservation law. Only joint readiness can change it. Work and phase
    labels come later and have total probability one.
    """
    base = d.ExponentialRepair(np.r_[2, np.ones(19, int)], *graph)
    base.hands[:] = np.eye(5)[4]
    links = base.mesh.pair.tolist()
    edge = links.index([0, 1])
    faces = [f for f, edges in enumerate(base.face_edges) if edge in edges]
    extra = [min(set(base.face_homes[f]) - {0, 1}) for f in faces]
    assert len(set(extra)) == 2
    route = [0, 1, 2, 3, 4, 0]
    moves = [
        d.Opportunity("load", links.index(sorted((a, b))), int(a > b))
        for a, b in zip(route, route[1:])
    ] * 3
    # Trace the carried prices back to the opening, before any questions.
    source = np.arange(20)
    for op in moves:
        a, b = base.actors(op)
        source[a], source[b] = source[b], source[a]
    cells = [0, 1, *extra]
    offers = [
        (d.Opportunity(kind, index, choice), weight / 60)
        for kind, weight in zip(("load", "face", "reserve"), d.OFFER_WEIGHTS, strict=True)
        for index, choice in (
            product(range(12), range(5)) if kind == "face" else product(range(30), range(2))
        )
    ]
    assert len(offers) == 180 and abs(sum(w for _, w in offers) - 1) < 1e-12
    values = np.empty((2,) * 4)
    for bits in np.ndindex(values.shape):
        sim = deepcopy(base)
        sim.reserve2.fill(64)
        sim.reserve2[source[cells]] += 32 * np.array(bits)
        sim.energy2 = sim.total()
        for op in moves:
            row, _ = sim.compare(op, Branch((0, 0)))
            assert row["outcome"] == "odd"
        assert sim.electric[edge] == -3
        assert min(sim.reserve2) >= 13
        assert np.all(abs(sim.cycles[:, faces].T @ sim.electric) > 2)
        if not any(bits):
            reference = sim.reserve2.copy()
            rates = [sim.readiness_amplitudes(sim.store_levels(i))[0] for i in (0, 1)]
            expected = (
                (4**4 - 3**4)
                * d.OFFER_WEIGHTS[0]
                / 60
                * np.prod([abs(sim.hands[i]) ** 2 @ rates[i] for i in (0, 1)])
            )
        difference = sim.reserve2 - reference
        assert np.array_equal(
            difference[cells], 32 * np.array(bits)
        ) and difference.sum() == 32 * sum(bits)
        total = 0.0
        for op, weight in offers:
            trial = deepcopy(sim)
            size = len(sim.actors(op))
            row, replies = trial.compare(op, Branch([0] * size))
            assert row["outcome"] != "insufficient_reserve"
            joint = np.prod([r["probabilities"][0] for r in replies[:size]])
            total += weight * joint * (int(trial.electric[edge]) ** 4 - 3**4)
        values[bits] = total
    r = np.exp(-1)
    # Difference in the two endpoint prices. Each face term survives.
    for _ in range(2):
        values = (values[0] - values[1]) / (1 - r)
    raw = float(values[0, 0])
    # Interpolate each remaining variable to zero.
    for _ in range(2):
        values = (values[1] - r * values[0]) / (1 - r)
    assert abs(values - expected) < 2e-12 and abs(raw - expected) > 1e-6
    return dict(raw=raw, isolated=float(values), direct=float(expected))


def certificate():
    """Check lower and upper rank bounds against integer ledger differences."""
    if not __debug__:
        raise RuntimeError("Enable assertions for the finite checks")
    graph = d.graph()
    matrix, basis, mixed = ledger_rows(graph)
    without = matrix[~mixed]
    assert len(without) == 3480
    count = np.zeros(360, dtype=np.int64)
    count[:300] = np.arange(300) // 5 % 3 != 1
    assert np.all(without @ count == 0) and np.count_nonzero(matrix @ count) == 60
    assert rank(np.column_stack((basis, count)).T, 101) == 42
    assert rank(basis.T, 101) == 41
    for p in (101, 1009):
        assert rank(matrix, p) == 319
        assert rank(without, p) == 318
    return dict(
        rows=len(matrix),
        columns=matrix.shape[1],
        rank=319,
        like_only=318,
        carried=carried_labels(graph),
        operators=operators(graph),
        single=probes(graph),
        ring=pump(graph),
        lottery=lottery(graph),
    )


if __name__ == "__main__":
    print(certificate())
