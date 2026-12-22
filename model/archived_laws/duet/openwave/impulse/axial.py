"""When does a signed relative phase on the 0–1 hop become observable?"""

from copy import deepcopy
from math import atan2, pi, sqrt
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter import flight
from model.candidate_laws.duet.openwave.free_age import price_calibration
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def opening(s, extra):
    loads = np.ones(20, int)
    loads[0] += s
    loads[4] -= s
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.reserve2[:] = 6
    sim.reserve2[[0, 1, 6]] = 7
    sim.reserve2[2] += extra
    sim.energy2 = sim.total()
    sim.check()
    return sim


def test_floor(s):
    """Every location of the single spare after the outward crossing."""
    base = opening(s, 0)
    base.apply(event(base, (0, 1), int(s < 0)))
    checks = 0
    for h in range(20):
        sim = deepcopy(base)
        sim.reserve2[:] = 6
        sim.reserve2[h] += 1
        sim.check()
        for j in (2, 5):
            for bit in (0, 1):
                r = sim.apply(event(sim, (1, j), bit))
                assert r["outcome"] == "insufficient_reserve"
                checks += 1
    for k in (-1, 1):
        u = law.pulse(1, k * pi / 6)[:3, :3]
        assert np.max(abs(u[1:, 0])) < 1e-13 and np.max(abs(u[0, 1:])) < 1e-13
    return checks


def finish(seed, s, phi, bit, ready):
    """One feasible continuation of each answer through cancellation.

    A face reads the local ready bit. The remaining participants' marks
    are irrelevant to the scored bit. Use a positive choice to continue.
    """
    sim = deepcopy(seed)
    op = law.Opportunity("face", 1, 0)
    assert sim.actors(op)[0] == 1
    r, a = sim.compare(op, Branch((bit, 0, 0, 0, 0)))
    assert abs(a[0]["probabilities"][0] - ready) < 1e-12
    assert r["before"] == r["after"]
    r, _ = sim.compare(event(sim, (0, 1), int(s > 0)), Branch((0, 0)))
    assert r["outcome"] == "odd" and r["after"]["load"] == [1 + s, 1]
    if phi:
        sim.hands[0, 1:3] *= np.exp(1j * phi)
    # The other signing hand has remained upper. The strict joint gate
    # is scalar on the product, so all opposite answers marginalize out.
    tags = np.zeros(5)
    for w in range(3):
        stop = deepcopy(sim)
        r, a = stop.compare(event(stop, (0, 4), 0), Branch((0, 0, 2, w)))
        assert r["outcome"] == "strict" and a[3]["home"] == a[5]["home"] == 4
        tags += a[3]["probabilities"][w] * np.array(a[5]["probabilities"])
    assert abs(tags.sum() - 1) < 1e-12
    _, adj, bound = flight.apparatus()
    assert np.all(stop.load == 1) and max(abs(stop.cycles.T @ stop.electric)) <= 2
    assert law.sphere._consent(stop.load, np.array(adj).T, bound) == 0
    bank = [1 << j for j in range(20)]
    for _ in range(bound):
        bank = [
            m | bank[i] | bank[j] | bank[k]
            for m, (i, j, k) in zip(bank, adj, strict=True)
        ]
    assert all(m == (1 << 20) - 1 for m in bank)
    return tags.tolist()


def record(s, extra, hold, phi):
    """The phi intervention is a sensitivity control only."""
    sim = opening(s, extra)
    weight = 1.0

    def ask(op, outcome):
        nonlocal weight
        n = len(sim.actors(op))
        r, answers = sim.compare(op, Branch((0,) * n))
        assert r["outcome"] == outcome
        weight *= np.prod([a["probabilities"][0] for a in answers[:n]])
        if len(answers) > n:
            # Tag 4 on the other, upper hand. Work filters on it are scalar.
            assert answers[-1]["answer"] == 4
            weight *= answers[-1]["probabilities"][4]
        return r

    prepare = ask(event(sim, (0, 6), int(s > 0)), "odd")
    assert prepare["port"] == 0 and prepare["before"] == prepare["after"]
    out = ask(event(sim, (0, 1), int(s < 0)), "odd")
    assert out["port"] == 1 and out["after"]["load"] == [1, 1 + s]
    if phi:
        sim.hands[1, 1:3] *= np.exp(-1j * phi)
    ask(event(sim, (0, 6), 1, "reserve"), "transferred")
    ask(event(sim, (0, 1), 0, "reserve"), "transferred")
    if hold:
        r = ask(event(sim, (0, 1), int(s < 0)), "odd")
        assert r["before"] == r["after"]
    else:
        ask(law.Opportunity("face", 1, 0), "stable")
    op = event(sim, (1, 2), int(s > 0))
    r = ask(op, "odd" if extra else "insufficient_reserve")
    assert r["before"] == r["after"] and r["before"]["reserve2"] == [7, 6 + extra]
    assert sim.mesh.port[op.index] == 0
    ready = price_calibration.next_ready(sim, 1)
    return dict(
        ready=ready,
        admission=float(weight),
        terminal_by_ready_wait=[finish(sim, s, phi, bit, ready) for bit in (0, 1)],
    )


def panel(s, cal, phi):
    g, e = cal["ground"], price_calibration.predicted(cal, 1, 3.5)
    delta = sqrt(g / e)
    step = cal["predicted_step"]
    u = law.pulse(0, s * pi / 6)[:3, :3]
    outward = law.pulse(1, -s * pi / 6)[:3, :3]
    lhs = []
    rhs = []
    results = []
    for hold in (False, True):
        rates = []
        for extra in (0, 1):
            rates.append(record(s, extra, hold, phi))
        results.append(rates)
        v = outward @ u[:, 0]
        if hold:
            v = outward.conj().T @ v
        # Four holder marks after generation through the 1-2 hold.
        a = u[0, 0] * delta**4 * v[0]
        b = (u[0, 1:] @ v[1:]) * np.exp(-4j * step)
        norm = delta**8 * abs(v[0]) ** 2 + sum(abs(v[1:]) ** 2)
        ground = (e - rates[1]["ready"]) / (e - g)
        z = 2 * a.conjugate() * b
        lhs.append([z.real, z.imag])
        rhs.append(norm * ground - abs(a) ** 2 - abs(b) ** 2)
    cos, sin = np.linalg.solve(lhs, rhs)
    angle = atan2(sin, cos)
    assert abs(complex(cos, sin) - np.exp(1j * phi)) < 1e-11
    return dict(
        sign=s,
        control=phi,
        decoded=angle,
        condition=float(np.linalg.cond(lhs)),
        determinant=float(np.linalg.det(lhs)),
        face_hold_by_low_high=results,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    cal = price_calibration.verify()["calibration"]
    count = 0
    tests = []
    for s in (1, -1):
        count += test_floor(s)
        group = [panel(s, cal, phi) for phi in (0.0, 0.7, -0.7)]
        low = np.array(
            [[a[0]["ready"] for a in r["face_hold_by_low_high"]] for r in group]
        )
        assert np.ptp(low) < 1e-12
        for k in (0, 1):
            records = [r["face_hold_by_low_high"][k][0] for r in group]
            assert same(records[0], records[1]) and same(records[0], records[2])
        tests.extend(group)
    return dict(ineligible=count, tests=tests)


if __name__ == "__main__":
    data = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(data, indent=2) + "\n")
    assert same(data, json.loads(RECEIPT.read_text()))
    for r in data["tests"]:
        print(
            r["sign"],
            r["decoded"],
            r["determinant"],
            [[a["ready"] for a in row] for row in r["face_hold_by_low_high"]],
        )
