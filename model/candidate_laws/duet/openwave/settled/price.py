"""Separate arm. A coherent sign travels through a written field before its last encounter."""

from collections import Counter
from copy import deepcopy
from itertools import pairwise
import json
from math import exp
import numpy as np

from .phase import (
    ACK,
    WRITER,
    Branch,
    FILTER,
    HERE,
    IDENTITY,
    SIG,
    contrast,
    event,
    kernel,
    law,
    loop,
    paths,
    return_calibration,
    same,
    test_vectors,
    tomography,
    turn,
    vector,
)


A = (8, 3, 2, 1, 0, 6, 15, 10, 14, 13, 18)
B = (8, 3, 2, 1, 0, 6, 16, 11, 12, 13, 18)
C = (8, 3, 2, 1, 5, 19, 9, 18)
REFERENCE = (8, 18)
ALT = (8, 17, 7, 16, 11, 12, 13, 18)


def prepare(graph, s):
    # The probe is positive at 8 with the opposite at 18.
    load = np.ones(20, int)
    load[2] += s
    load[0] -= s
    load[8] += 1
    load[18] -= 1
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = IDENTITY[4]
    sim.hands[8] = law.basis(0)[:, 0]
    for i, j in pairwise(WRITER):
        rec, _ = sim.compare(
            loop.move(sim, i, j, s),
            Branch((0, 0, 2, 2, 4, 4) if j == 0 else (0, 0, 2, 4)),
        )
        assert rec["outcome"] == ("strict" if j == 0 else "odd")
    r, _ = sim.compare(law.Opportunity("face", 0, 0), Branch([0] * 5))
    assert r["outcome"] == "released" and np.max(abs(sim.cycles.T @ sim.electric)) == 2
    for i, j in pairwise(ACK[:-1]):
        r, _ = sim.compare(
            event(sim, sorted((i, j)), int(i > j), "reserve"), Branch([0, 0])
        )
        assert r["outcome"] == "transferred"
    return sim


def final_map(sim, op, i):
    X, F, Aout = [], [], []
    assert np.allclose(abs(sim.hands[18]), IDENTITY[4])
    for v in test_vectors():
        sim.hands[i] = v
        X.append(vector(v))
        f = np.zeros(25, complex)
        for bits in ((1, 1), (1, 0), (0, 1)):
            other = deepcopy(sim)
            rec, ans = other.compare(op, Branch(bits))
            assert rec["outcome"] == "waiting"
            f += np.prod(
                [a["probabilities"][b] for a, b in zip(ans, bits, strict=True)]
            ) * vector(other.hands[i])
        F.append(f)
        h = sim.actors(op).index(18)
        p = np.zeros(5)
        for w in range(3):
            rec, a = deepcopy(sim).compare(op, Branch((0,) * (2 + h) + (w,)))
            assert rec["outcome"] == "strict"
            assert a[2 + h]["home"] == a[4 + h]["home"] == 18
            p += (
                a[0]["probabilities"][0]
                * a[1]["probabilities"][0]
                * a[2 + h]["probabilities"][w]
                * np.array(a[4 + h]["probabilities"])
            )
        Aout.append(p)
    return np.linalg.solve(np.array(X) - np.array(F), np.array(Aout))


def native(seed, route, memory):
    sim = deepcopy(seed)
    out = np.stack([vector(law.basis(j)[:, 0]) for j in (0, 1)])
    op = event(sim, (3, 8), 0, "reserve")
    if () not in memory:
        memory[()] = tomography(sim, op, 8, 3, False)
    out = out @ memory[()]
    sim.compare(op, Branch((0, 0)))
    bills = []
    holders = []
    partners = []
    ports = []
    for k, (i, j) in enumerate(pairwise(route)):
        holders.append(int(sim.reserve2[i]))
        partners.append(int(sim.reserve2[j]))
        op = loop.move(sim, i, j, 1)
        if j == 18:
            # Both winner choices give the same final cancellation.
            assert sim.load_branch(op.index, 0) == sim.load_branch(op.index, 1)
        prefix = route[: k + 2]
        if prefix not in memory:
            memory[prefix] = (
                final_map(sim, op, i) if j == 18 else tomography(sim, op, i, j, False)
            )
        out = out @ memory[prefix]
        rec, _ = sim.compare(op, Branch((0, 0)))
        assert rec["outcome"] == ("strict" if j == 18 else "odd")
        bills.append(sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"]))
        ports.append(int(rec["port"]))
    assert np.max(abs(out.imag)) < 1e-11 and np.max(abs(out.sum(axis=1) - 1)) < 1e-11
    return bills, holders, partners, ports, out.real


def corrected(bills, holders, partners, ports, theta):
    a = np.stack([vector(law.basis(j)[:, 0]).reshape(5, 5) for j in (0, 1)]) * kernel(
        38, 38
    )
    for q, r, k in zip(holders, partners, ports, strict=True):
        u = turn(k, 1)
        a = u @ (a * kernel(q, r)) @ u.conj().T
    a = SIG @ a @ SIG * (FILTER.T @ FILTER)
    z = (2 * len(bills) - 4 - sum(bills)) / 4

    def response(f):
        b = law.basis(18)
        delta = np.diag([1.0] * 3 + [np.exp(-1j * theta * f)] * 2)
        return np.diagonal(
            b.conj().T @ delta @ a @ delta.conj().T @ b, axis1=-2, axis2=-1
        ).real

    return z, response(z), contrast(response(0))


def catalogue(prices, ports, theta):
    # Exact contact direction convention of the upper source.
    totals = Counter()
    max_err = 0
    smallest = 1.0
    for route, w in paths.routes(8, 18):
        incoming = [prices[i] for i in route[1:]]
        p = [ports[tuple(sorted((i, j)))] for i, j in pairwise(route)]
        z = []
        for s in (1, -1):
            bills = []
            holders = []
            q = 39
            for i, j in pairwise(route):
                g = s * (1 if i < j else -1) if {i, j} in ({0, 1}, {1, 2}) else 0
                d = (2 if j != 18 else -2) - 4 * g
                bills.append(d)
                holders.append(q)
                q -= d // 2
                assert q >= 6
            integral, ans, z0 = corrected(bills, holders, incoming, p, theta)
            z.append(contrast(ans))
            smallest = min(smallest, abs(z0))
            assert abs(contrast(ans) / z0 - np.exp(-1j * theta * integral)) < 1e-9
            if s == 1:
                totals[int(integral)] += w
        max_err = max(
            max_err, abs(np.angle(z[0] / z[1] * np.exp(-2j * theta * integral)))
        )
    assert (
        sum(totals.values()) == paths.TREES
        and 30 * sum(k * v for k, v in totals.items()) == paths.TREES
    )
    return dict(
        masses={str(k): v for k, v in sorted(totals.items())},
        mean_integral="1/30",
        mean_bill="-1/30",
        min_contrast=smallest,
        max_uncorrected_error=float(max_err),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    theta = return_calibration.verify()["angle"]
    ports = {
        tuple(e): int(k)
        for e, k in zip(graph[0].pair.tolist(), graph[0].port, strict=True)
    }
    seeds = {s: prepare(graph, s) for s in (1, -1)}
    prices = seeds[1].reserve2.copy()
    prices[3] -= 1
    prices[8] += 1
    result = catalogue(prices, ports, theta)
    cache = {1: {}, -1: {}}
    examples = []
    for route in (A, B, C, REFERENCE, ALT):
        zz = []
        ref = []
        signs = []
        for s in (1, -1):
            bills, h, p, k, observed = native(seeds[s], route, cache[s])
            integral, predicted, z0 = corrected(bills, h, p, k, theta)
            assert np.max(abs(predicted - observed)) < 1e-11
            zz.append(contrast(observed))
            ref.append(z0)
            signs.append(
                dict(
                    s=s,
                    bills=bills,
                    holders=h,
                    partners=p,
                    ports=k,
                    mean_ready_ticks=sum(
                        exp(law.BETA * (P / 2 - law.GAMMA)) for P in p
                    ),
                    integral=integral,
                    native=observed.tolist(),
                    contrast=[zz[-1].real, zz[-1].imag],
                )
            )
        ratio = zz[0] / zz[1]
        corrected_ratio = ratio * ref[1] / ref[0]
        assert abs(corrected_ratio - np.exp(2j * theta * integral)) < 1e-11
        examples.append(
            dict(
                route=list(route),
                raw_angle=float(np.angle(ratio)),
                corrected_angle=float(np.angle(corrected_ratio)),
                arms=signs,
            )
        )
    for left, right in zip(examples[0]["arms"], examples[1]["arms"], strict=True):
        for key in ("bills", "holders", "partners", "mean_ready_ticks", "integral"):
            assert left[key] == right[key]
        assert sorted(left["ports"]) == sorted(right["ports"])
        assert np.max(abs(np.array(left["native"]) - right["native"])) > 0.001
    result["examples"] = examples
    return result


if __name__ == "__main__":
    result = collect()
    p = HERE / "price.json"
    if not p.exists():
        p.write_text(json.dumps(result, indent=2) + "\n")
    assert same(result, json.loads(p.read_text()))
    print({k: v for k, v in result.items() if k != "examples"})
    for x in result["examples"]:
        a = x["arms"][0]
        print(
            x["route"],
            sum(a["bills"]),
            a["contrast"],
            x["raw_angle"],
            x["corrected_angle"],
            a["mean_ready_ticks"],
        )
