"""Signed work from the next local answer, followed by a held-out face payment."""

from copy import deepcopy
from itertools import pairwise, product
import json
from math import asinh, ceil, floor, log, pi, sinh, sqrt
from pathlib import Path
import sys

from flint import arb, ctx
import numpy as np
from scipy.linalg import eigh
from scipy.stats import binomtest

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from . import bounds, generate, spending

OUT = Path(__file__).with_suffix(".json")
N = 131072
SEED = 202612220622
ORIENTATIONS = tuple(product((1, -1), repeat=2))
CIRCUITS = ((4, 0, 1, 2, 3, 4), (14, 19, 5, 15, 10, 14))
# Last contact in each path is the probe. Everything before it avoids that edge.
PATHS = (
    (11, 16, 6, 0, 1),
    (11, 16, 6, 0, 1, 5),
    (11, 16, 6, 0, 1, 5, 15),
    (11, 16, 6, 15),
    (11, 16, 6, 0),
)


def bound():
    with ctx.workprec(160):
        _, g, turns, _ = bounds.geometric()
        for k, (u, v) in turns.items():
            uv = u.conjugate().transpose() * v
            overlap = abs((g.conjugate().transpose() * uv * g)[0, 0]) ** 2
            target = arb(1) if k == 1 else arb(19) / 25
            assert abs(overlap - target) < arb("1e-38")
        t = arb(6).sqrt() / 5
        eta = 2 * (t * (arb(1) / 32).sinh()).asinh()
        assert arb("0.0306224090") < eta < arb("0.0306224091") < arb(1) / 32
        return float(eta)


def contact(sim, h, j, move):
    bit = int((h > j) != (sim.load[h] == 0))
    op = event(sim, sorted((h, j)), bit if move else 1 - bit)
    rec, answers = sim.compare(op, Branch([0, 0]))
    assert rec["outcome"] == "odd"
    assert (sim.load[h] == 1) == move
    return rec, answers


def travel(sim, path):
    for h, j in pairwise(path):
        assert sim.load[h] != 1 and sim.load[j] == 1
        contact(sim, h, j, True)


def observed(sim, h):
    """The first reply precedes the action for every possible address."""
    face = next(f for f, homes in enumerate(sim.face_homes) if h in homes)
    _, answers = sim.compare(law.Opportunity("face", face, 0), Branch([0] * 5))
    return next(a["probabilities"][0] for a in answers if a["home"] == h)


def pair(sim, h, j):
    rates = []
    for move in (False, True):
        cut = deepcopy(sim)
        rec, answers = contact(cut, h, j, move)
        odds = [x["probabilities"][0] for x in answers[:2]]
        if not move:
            shared = odds
        else:
            np.testing.assert_allclose(odds, shared, rtol=0, atol=1e-14)
        rates.append(float(observed(cut, j if move else h)))
    return rates, (sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"])) // 2


def sharp(graph, beta, eta):
    """Attain both ends with legitimate pre-comparison hands on a blank edge."""
    scores = np.array([0, 1, 1, law.GAMMA, law.GAMMA])
    effect = np.diag(np.exp(beta * scores))
    out = []
    for port in (0, 1, 5):
        for angle in (pi / 6, pi / 5):
            m, h = [law.pulse(port, z) for z in (-angle, angle)]
            ev, vec = eigh(m.conj().T @ effect @ m, h.conj().T @ effect @ h)
            error = 2 * log(ev[-1]) / beta
            if angle != pi / 6:
                if port != 1:
                    assert error > 1
                continue
            assert abs(error - (0 if port == 1 else 2 * eta / beta)) < 1e-12
            for k in (0, 4):
                loads = np.ones(20, int)
                loads[0] = 2
                sim = law.ExponentialRepair(loads, *graph)
                _, (ready, _) = sim.readiness_amplitudes(sim.store_levels(0))
                x = vec[:, k] / ready
                sim.hands[0] = x / np.linalg.norm(x)
                j = {0: 6, 1: 1, 5: 4}[port]
                (hold, move), cost = pair(sim, 0, j)
                estimate = 2 * log(move / hold) / beta
                assert cost == 1 and abs(estimate - 1 - 2 * log(ev[k]) / beta) < 1e-12
                out.append(float(estimate))
    return [min(out), max(out)], 4 * asinh(
        sqrt(24 / 25) * np.sin(pi / 5) * sinh(beta / 2)
    ) / beta


def sources(graph, orientation, sign, laps=(2, 2), *, extra4=0, partner=False):
    loads = np.ones(20, int)
    loads[[4, 14]] += orientation
    loads[[7, 13]] -= orientation
    loads[11] += sign
    if partner:
        loads[9] -= sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[11] = 23
    sim.reserve2[4] += extra4
    sim.energy2 = sim.total()
    sim.check()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[11] = law.OPENING
    for path, other, n in zip(CIRCUITS, (7, 13), laps, strict=True):
        for _ in range(n):
            for h, j in pairwise(path):
                bit = int((h > j) != (sim.load[h] == 0))
                op = event(sim, sorted((h, j)), bit)
                rec, _ = sim.compare(op, Branch([0, 0, 0, 4]))
                assert rec["outcome"] == "odd" and sim.load[h] == 1
        op = event(sim, sorted((path[0], other)), 0)
        rec, _ = sim.compare(op, Branch([0, 0, 0, 0, 4, 4]))
        assert rec["outcome"] == "strict"
    assert np.count_nonzero(sim.load - 1) == 1 + int(partner)
    assert sim.load[11] == 1 + sign and sim.load[9] == 1 - int(partner) * sign
    assert min(abs(sim.hands[i, 4]) for i in range(20) if i != 11) > 1 - 1e-13
    return sim


def payment(sim, predicted, beta):
    """Independent branch before the probes. Keep every refusal and payee."""
    face = 5
    homes = sim.face_homes[face]
    idx = homes.index(15)
    entries, actors, _, _ = generate.table()
    exposure = sum(o.kind == "face" and o.index == face for o in entries) / int(
        np.isin(actors, homes).any(axis=1).sum()
    )
    initial = float(observed(deepcopy(sim), 15))
    ready = float(np.prod([observed(deepcopy(sim), h) for h in homes]))
    forecast = initial * (1 + ready * np.expm1(-beta * predicted) / 5)
    total = second = 0.0
    for payee in range(5):
        for mask in product((0, 1), repeat=5):
            cut = deepcopy(sim)
            rec, ans = cut.compare(law.Opportunity("face", face, payee), Branch(mask))
            weight = (
                np.prod([a["probabilities"][b] for a, b in zip(ans, mask, strict=True)])
                / 5
            )
            received = int((cut.reserve2[15] - sim.reserve2[15]) // 2)
            if payee == idx and not any(mask):
                actual = received
            else:
                assert received == 0
            assert (rec["outcome"] == "waiting") == any(mask)
            second += weight * observed(cut, 15)
            total += weight
    assert abs(total - 1) < 1e-12
    assert abs(second - forecast) < 1e-12 and actual == predicted
    assert exposure == 1 / 18
    return actual, dict(
        address=exposure,
        first=initial,
        approval=ready,
        second=float(second),
        forecast=float(forecast),
        joint=float(second * exposure),
    )


def odds(lo, hi):
    return list(range(2 * ceil((lo - 1) / 2) + 1, 2 * floor((hi - 1) / 2) + 2, 2))


def sample(rng, hold, move, beta, eta):
    # Aggregate independent draws conditional on the two approved settings.
    counts = rng.binomial(N, [hold, move]).tolist()
    level = 1 - 0.01 / (2 * len(PATHS) * len(ORIENTATIONS))
    h, m = [binomtest(k, N).proportion_ci(level) for k in counts]
    lo = 2 * (log(m.low / h.high) - eta) / beta
    hi = 2 * (log(m.high / h.low) + eta) / beta
    return dict(yes=counts, interval=[lo, hi], compatible=odds(lo, hi))


def panel(sim, sign, beta, eta, rng):
    rows = []
    for path in PATHS:
        h, j = path[-2:]
        prep = deepcopy(sim)
        travel(prep, path[:-1])
        index = event(prep, sorted((h, j)), 0).index
        assert (
            index in sim.face_edges[5] and prep.electric[index] == sim.electric[index]
        )
        (hold, move), paid = pair(prep, h, j)
        estimate = 2 * log(move / hold) / beta
        cost = 2 * floor(estimate / 2) + 1
        assert abs(estimate - cost) <= 2 * eta / beta + 1e-11 and paid == cost
        gain = sign if h > j else -sign
        field = (cost - 1) // (2 * gain)
        assert field == sim.electric[index]
        orientation = int(sim.cycles[index, 5])
        row = dict(
            contact=[h, j],
            hold=hold,
            move=move,
            estimate=estimate,
            cost=cost,
            signed=field * orientation,
        )
        if sign > 0:
            row["sample"] = sample(rng, hold, move, beta, eta)
            row["terms"] = [
                orientation * ((c - 1) // (2 * gain))
                for c in row["sample"]["compatible"]
            ]
        rows.append(row)
    assert len({tuple(sorted(r["contact"])) for r in rows}) == 5
    predicted = max(0, 2 * abs(sum(r["signed"] for r in rows)) - 5)
    observed, clock = payment(sim, predicted, beta)
    payments = (
        sorted(
            {max(0, 2 * abs(sum(v)) - 5) for v in product(*(r["terms"] for r in rows))}
        )
        if sign > 0
        else []
    )
    if sign > 0:
        assert all(r["sample"]["compatible"] == [r["cost"]] for r in rows)
        assert payments == [observed]
    return dict(
        probe=sign,
        rows=rows,
        observed=observed,
        predicted=predicted,
        clock=clock,
        compatible=payments,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    assert set(map(int, graph[0].port)) == {0, 1, 5}
    eta = bound()
    beta = spending.verify()["calibration"]["per_unit"]
    assert abs(beta - law.BETA) < 1e-14
    limits, changed = sharp(graph, beta, eta)
    assert changed > 1
    rng = np.random.Generator(np.random.PCG64(SEED))
    data = []
    for orientations in ORIENTATIONS:
        for sign in (1, -1):
            sim = sources(graph, orientations, sign)
            unsigned = [sim.reserve2.tolist(), (sim.electric**2).tolist()]
            if not data:
                first = unsigned
            assert first == unsigned
            rec = panel(sim, sign, beta, eta, rng)
            rec["orientations"] = list(orientations)
            data.append(rec)
    assert {r["observed"] for r in data} == {0, 3}
    for r in data:
        a, b = r["orientations"]
        assert r["observed"] == (3 if a == b else 0)
        gap = r["clock"]["first"] - r["clock"]["second"]
        assert 0.000146 < gap < 0.000147 if a == b else abs(gap) < 1e-13
    assert all(
        abs(r["clock"]["first"] - data[0]["clock"]["first"]) < 1e-13 for r in data
    )
    assert all(
        abs(r["clock"]["approval"] - data[0]["clock"]["approval"]) < 1e-13 for r in data
    )
    assert {v["cost"] for r in data for v in r["rows"]} == {-3, 1, 5}
    return dict(
        eta=eta,
        width=2 * eta / beta,
        sharp=limits,
        changed=float(changed),
        n=N,
        seed=SEED,
        cases=data,
    )


def verify():
    report = collect()
    if not same(report, json.loads(OUT.read_text())):
        raise ValueError("Changed next-answer bill")
    return report


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["sharp"])
