"""A native two-quadrature test through the full wait distribution on Duet."""

from copy import deepcopy
from functools import cache
from itertools import combinations, pairwise, product
import json
from math import exp, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop, return_calibration
from model.candidate_laws.duet.openwave.writer import paths
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

HERE = Path(__file__).parent
WRITER = (2, 3, 4, 0)
ACK = (0, 4, 3, 8)
PATHS = ((8, 3, 2, 1), (8, 3, 4, 0, 1), (8, 18, 9, 19, 5, 1))
BETA = law.BETA
IDENTITY = np.eye(5, dtype=complex)
FILTER = np.sqrt(
    (1 - law.STRENGTH) / 3
    + law.STRENGTH * (law.GROUP == np.asarray(law.LEVELS)[:, None])
)
SIG = np.eye(5) - 2 * law.DOUBLET


def vector(x):
    return np.outer(x, x.conj()).ravel()


def prepare(graph, s, t):
    load = np.ones(20, int)
    load[2] += s
    load[0] -= s
    load[8] += t
    load[1] -= t
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = IDENTITY[4]
    sim.hands[8] = law.basis(0)[:, 0]
    accept = 1.0
    # A representative ready word for the all-upper preparation and the
    # two reserve transfers before 8's first contact. Tag 4 only is selected.
    for i, j in pairwise(WRITER):
        op = loop.move(sim, i, j, s)
        choices = (0, 0, 2, 2, 4, 4) if j == 0 else (0, 0, 2, 4)
        rec, reads = sim.compare(op, Branch(choices))
        assert rec["outcome"] == ("strict" if j == 0 else "odd")
        for a in reads:
            if a["kind"] == "phase":
                accept *= a["probabilities"][4]
    r, _ = sim.compare(law.Opportunity("face", 0, 0), Branch([0] * 5))
    assert r["outcome"] == "released" and np.max(abs(sim.cycles.T @ sim.electric)) == 2
    for i, j in pairwise(ACK[:-1]):
        r, _ = sim.compare(
            event(sim, sorted((i, j)), int(i > j), "reserve"), Branch([0, 0])
        )
        assert r["outcome"] == "transferred"
    assert sim.reserve2[3] == sim.reserve2[8] == 38
    return sim, accept


@cache
def kernel(Q, P):
    # Q and P are in half units. R and W are the carrier's filter entries.
    r = np.exp(-BETA * (Q / 2 - law.SCORES))
    q = exp(-BETA * (P / 2 - law.GAMMA))
    ready = np.sqrt(r) * np.exp(1j * BETA * (Q / 2 - law.SCORES))
    wait = np.sqrt(1 - r)
    z = np.outer(ready, ready.conj())
    k = q * z / (1 - (1 - q) * z - np.outer(wait, wait))
    assert np.max(abs(np.diag(k) - 1)) < 1e-12
    return k


@cache
def turn(port, t):
    return law.pulse(port, -t * pi / 6)


def forecast(route, t, prices, ports):
    # Forecast with all link contributions suppressed, then apply the
    # integrated rotation only at readout. The source never enters.
    inputs = np.stack([vector(law.basis(j)[:, 0]).reshape(5, 5) for j in (0, 1)])
    a = inputs * kernel(38, 38)
    q = 39
    for i, j in pairwise(route):
        u = turn(ports[tuple(sorted((i, j)))], t)
        if j == 1:
            u = u @ SIG
        a = u @ (a * kernel(q, int(prices[j]))) @ u.conj().T
        q -= 1
    return a * (FILTER.T @ FILTER)


def terminal(a, rotation):
    u = np.diag([1.0] * 3 + [rotation] * 2)
    b = law.basis(1)
    result = np.diagonal(b.conj().T @ u @ a @ u.conj().T @ b, axis1=-2, axis2=-1).real
    assert np.max(abs(result.sum(axis=1) - 1)) < 1e-11
    return result


def contrast(p):
    x, y = p[:, 0] - p[:, 3]
    return complex(x, -y)


def test_vectors():
    for i in IDENTITY:
        yield i
    for i, j in combinations(IDENTITY, 2):
        for z in (1, 1j):
            yield (i + z * j) / sqrt(2)


def tomography(sim, op, i, j, stop):
    """Independently recover native probabilities by linear extension.

    The injected basis rays below test the implementation, not new trials.
    Only two specified coherent launches supply the reported probabilities.
    """
    X, A, F = [], [], []
    assert np.allclose(abs(sim.hands[j]), IDENTITY[4])  # unused partner
    for v in test_vectors():
        sim.hands[i] = v
        X.append(vector(v))
        f = np.zeros(25, complex)
        for bits in ((1, 1), (0, 1), (1, 0)):
            cur = deepcopy(sim)
            rec, answers = cur.compare(op, Branch(bits))
            assert rec["outcome"] == "waiting"
            p = np.prod(
                [a["probabilities"][b] for a, b in zip(answers, bits, strict=True)]
            )
            f += p * vector(cur.hands[i])
        F.append(f)
        cur = deepcopy(sim)
        rec, answers = cur.compare(op, Branch([0, 0]))
        joint = answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
        if not stop:
            A.append(joint * vector(cur.hands[i if op.kind == "reserve" else j]))
        else:
            # On 1's final strict comparison its partner is entirely upper.
            # The two outputs factor. Marginalize 1's noisy work and other
            # answers, retaining only the native phase result at 1.
            assert rec["outcome"] == "strict" and j == 1
            p = np.zeros(5)
            h = sim.actors(op).index(j)
            for w in range(3):
                _, r = deepcopy(sim).compare(op, Branch((0,) * (2 + h) + (w,)))
                assert r[2 + h]["home"] == r[4 + h]["home"] == 1
                p += r[2 + h]["probabilities"][w] * np.array(r[4 + h]["probabilities"])
            assert abs(p.sum() - 1) < 1e-12
            A.append(joint * p)
    # Entries in X are input rows. Native attempts decompose into F and A.
    # The repeated-attempt map G solves XG = A + FG.
    return np.linalg.solve(np.array(X) - np.array(F), np.array(A))


def native(seed, t, route):
    sim = deepcopy(seed)
    rows = np.stack([vector(law.basis(j)[:, 0]) for j in (0, 1)])
    op = event(sim, (3, 8), 0, "reserve")
    rows = rows @ tomography(sim, op, 8, 3, False)
    r, _ = sim.compare(op, Branch((0, 0)))
    assert r["outcome"] == "transferred"
    debit = 0
    for i, j in pairwise(route):
        op = loop.move(sim, i, j, t)
        rows = rows @ tomography(sim, op, i, j, j == 1)
        rec, _ = sim.compare(op, Branch((0, 0)))
        debit += sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"])
        assert rec["outcome"] == ("strict" if j == 1 else "odd")
    sim.check()
    assert np.max(abs(rows.imag)) < 1e-11 and np.max(abs(rows.sum(axis=1) - 1)) < 1e-11
    return rows.real, debit


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    angle = return_calibration.verify()["angle"]
    ports = {
        tuple(e): int(p)
        for e, p in zip(graph[0].pair.tolist(), graph[0].port, strict=True)
    }
    seats = {}
    chances = {}
    for s, t in product((1, -1), repeat=2):
        seed, chance = prepare(graph, s, t)
        seats[s, t] = seed
        chances[str((s, t))] = chance
    prices = seats[1, 1].reserve2.copy()
    prices[3] -= 1
    prices[8] += 1
    approaches = {2: -1, 0: 1, 5: 0}
    counts = {i: 0 for i in approaches}
    weights = counts.copy()
    examples = []
    visibility = 1.0
    paths_seen = 0
    signed_total = 0
    for route, w in paths.routes(8, 1):
        paths_seen += 1
        k = route[-2]
        counts[k] += 1
        weights[k] += w
        signed_total += w * approaches[k]
        for t in (1, -1):
            a = forecast(route, t, prices, ports)
            z = contrast(terminal(a, 1))
            visibility = min(visibility, abs(z))
            if route not in PATHS:
                continue
            prob = []
            values = []
            costs = []
            for s in (1, -1):
                p, bill = native(seats[s, t], t, route)
                # Holder work alone gives the rotation for both raw settings.
                inferred = (2 * (len(route) - 1) - 4 - bill) / (4 * t)
                assert inferred == s * approaches[k]
                pred = terminal(a, np.exp(-1j * angle * inferred))
                assert np.max(abs(p - pred)) < 1e-11
                prob.append(p.tolist())
                costs.append(bill)
                values.append(contrast(p))
            ratio = values[0] / values[1]
            recovered = -ratio.imag / sin(2 * angle)
            assert abs(recovered - approaches[k]) < 1e-11
            examples.append(
                dict(
                    route=list(route),
                    probe=t,
                    writer_pm_half_bills=costs,
                    terminal=prob,
                    abs_contrast=abs(z),
                    angle=float(np.angle(ratio)),
                    decoded=recovered,
                )
            )
    assert paths_seen == 716 and sum(weights.values()) == paths.TREES
    assert signed_total * 12 == -paths.TREES and len(examples) == 6
    assert {k: v * 60 for k, v in weights.items()} == {
        k: v * paths.TREES for k, v in {2: 24, 0: 19, 5: 17}.items()
    }
    return dict(
        tag4=chances,
        paths=paths_seen,
        counts={str(k): v for k, v in counts.items()},
        weights={str(k): v for k, v in weights.items()},
        denominator=paths.TREES,
        mean="-1/12",
        min_predicted_visibility=visibility,
        examples=examples,
    )


if __name__ == "__main__":
    result = collect()
    out = HERE / "phase.json"
    if not out.exists():
        out.write_text(json.dumps(result, indent=2) + "\n")
    assert same(result, json.loads(out.read_text()))
    print({k: v for k, v in result.items() if k != "examples"})
    for v in result["examples"]:
        print(
            v["route"],
            v["probe"],
            v["writer_pm_half_bills"],
            v["abs_contrast"],
            v["angle"],
            v["decoded"],
        )
