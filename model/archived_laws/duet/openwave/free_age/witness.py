"""Duet free-support frequency witness. Deterministic branch checks, no random trials."""

from copy import deepcopy
import json
from math import cos, exp, log10, sin, sqrt
from pathlib import Path
import numpy as np

from model.candidate_laws.duet import candidate as law

HERE = Path(__file__).resolve().parent

N = (1, 2, 3, 8, 16, 25, 50, 75, 100, 101)
OMEGA = 1 / 16
DELTA = exp(-1 / 32)


def contrast(sign):
    # Triplet projector overlap with the launch ground ray is 2/5.
    u = (sqrt(3) + sign * 1j) / 2
    h = 1 + (u - 1) * 2 / 5
    return h * h, (u - 1) ** 2 * 6 / 25


def formula(sign, n):
    a, b = contrast(sign)
    amp = a * DELTA**n + b * complex(cos(n * OMEGA), -sin(n * OMEGA))
    ground = abs(amp) ** 2
    norm = abs(a) * DELTA ** (2 * n) + 1 - abs(a)
    # The final answer ready weights the ground population once more.
    return DELTA**2 * ground / (norm + (DELTA**2 - 1) * ground)


def recover(p, sign, n):
    a, b = contrast(sign)
    norm = abs(a) * DELTA ** (2 * n) + 1 - abs(a)
    ground = norm * p / (DELTA**2 + (1 - DELTA**2) * p)
    return (ground - abs(a) ** 2 * DELTA ** (2 * n) - abs(b) ** 2) / DELTA**n


def ask(sim, op, tail, expected):
    homes = sim.actors(op)
    answers = ["ready"] * len(homes) + tail
    rec, replies = sim.compare(op, recorded_choices=[dict(answer=a) for a in answers])
    assert rec["outcome"] == expected and len(replies) == len(answers)
    chance = {"load": 13 / 1200, "face": 1 / 240, "reserve": 1 / 600}[op.kind]
    for r in replies:
        options = dict(
            readiness=["ready", "wait"], work=[0, 1, 3], phase=list(range(5))
        )[r["kind"]]
        chance *= r["probabilities"][options.index(r["answer"])]
    assert 0 < chance < 1
    return log10(chance), replies


def trial(graph, sign, n, face, pre=False, charge=1):
    # Set 0 double, 1 vacant and every other load single.
    opening = np.ones(20, int)
    opening[0], opening[1] = 1 + charge, 1 - charge
    sim = law.ExponentialRepair(opening, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 4, 6]] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.energy2 = sim.total()
    mesh = graph[0]
    side = mesh.pair.tolist().index([0, 4])
    end = mesh.pair.tolist().index([0, 1])
    assert mesh.port[side] == 5 and mesh.port[end] == 1
    first = law.Opportunity("load", side, int(sign * charge > 0))
    second = law.Opportunity("load", side, int(charge > 0))
    extras = [law.Opportunity("face", face, 0)] * (n - 1)
    trip = extras + [first, second] if pre else [first] + extras + [second]
    log_weight = 0.0
    ticks = [0] * 20
    holder = 0
    between = 0
    seen = 0
    for op in trip:
        homes = sim.actors(op)
        for h in homes:
            ticks[h] += 1
        if seen == 1:
            between += int(holder in homes)
        if op.kind == "load":
            seen += 1
            # On outward and return swaps, the single left behind is
            # measured. Keep this fixed, positive work/phase branch.
            tail = [3, 4] if sign < 0 else []
            mass, _ = ask(sim, op, tail, "odd")
            if sign < 0:
                holder = 4 - holder
            assert sim.load[holder] == 1 + charge
        else:
            mass, _ = ask(sim, op, [], "stable")
        log_weight += mass
    assert seen == 2 and holder == 0 and not sim.electric.any()
    assert np.array_equal(sim.load, opening)
    assert sim.reserve2.tolist() == [6 + int(h in (0, 4, 6)) for h in range(20)]
    # Keep home 0's terminal work and tag fixed. Marginalize both native
    # responses at 1 by branching on work then summing its two ground tags.
    strict = law.Opportunity("load", end, 0)
    ticks[0] += 1
    ticks[1] += 1
    pooled = 0.0
    den = 0.0
    ground_mass = 0.0
    for j, work in enumerate([0, 1, 3]):
        final = deepcopy(sim)
        mass, reply = ask(final, strict, [3, work, 4, 0], "strict")
        assert (
            np.all(final.load == 1) and max(abs(final.cycles.T @ final.electric)) <= 2
        )
        assert reply[3]["home"] == reply[5]["home"] == 1
        p = reply[3]["probabilities"][j]
        tags = reply[5]["probabilities"]
        assert abs(tags[0] - tags[3]) < 1e-12 and tags[4] < 1e-24
        den += p
        pooled += p * (tags[0] + tags[3])
        # Include both equal-probability ground tags in the atom.
        ground_mass += 2 * 10**mass
    assert abs(den - 1) < 1e-12
    assert abs(pooled - formula(sign * charge, between)) < 2e-12
    # Alternative next offer without either work or phase detector. The
    # spare half at 0 can be paid to 1 on two ready answers.
    bare = deepcopy(sim)
    reserve = law.Opportunity("reserve", end, 0)
    extra, paid = ask(bare, reserve, [], "transferred")
    assert len(paid) == 2 and len(reply) == 6
    receiver = exp((sqrt(5) - 3) / 32)
    base = exp(-2.5 / 16)
    prior = pooled / (DELTA**2 + (1 - DELTA**2) * pooled)
    ready = paid[0]["probabilities"][0]
    assert abs(ready - base * (1 - (1 - DELTA**2) * prior)) < 2e-12
    assert abs(ready - reply[0]["probabilities"][0]) < 2e-12
    assert abs(paid[1]["probabilities"][0] - receiver) < 1e-12
    transfer = ready * receiver
    assert abs(10**extra - transfer / 600) < 1e-14
    # Keep only participant answers to this detector-free comparison.
    from_paid = (1 - transfer / (base * receiver)) / (1 - DELTA**2)
    inferred = DELTA**2 * from_paid / (1 - (1 - DELTA**2) * from_paid)
    assert abs(inferred - pooled) < 2e-12
    return dict(
        p=pooled,
        inferred=inferred,
        transfer=transfer,
        ticks=[ticks[h] for h in (0, 4, 1)],
        between=between,
        log10_ground_branch=log_weight + log10(ground_mass),
    )


def main():
    graph = law.graph()
    report = {}
    a, b = contrast(1)
    coef = 2 * a.conjugate() * b
    assert abs(coef.real) > 0.11 and abs(coef.imag) > 0.012
    for n in N:
        by_sign = {}
        phases = []
        bare = []
        for sign in (1, -1):
            same = trial(graph, sign, n, 0)
            reflected = trial(graph, -sign, n, 0, charge=-1)
            assert abs(same["p"] - reflected["p"]) < 2e-12
            assert abs(same["transfer"] - reflected["transfer"]) < 2e-12
            early = trial(graph, sign, n, 0, pre=True)
            four = trial(graph, sign, n, 10)
            zero = trial(graph, sign, n, 5)
            assert same["ticks"] == early["ticks"] == [n + 2, n + 1, n]
            assert same["between"] == n and early["between"] == 1
            assert four["between"] == (n if sign < 0 else 1)
            assert zero["between"] == (n if sign > 0 else 1)
            assert four["ticks"] == [3, n + 1, 1] and zero["ticks"] == [n + 2, 2, n]
            phases.append(recover(same["p"], sign, n))
            bare.append(recover(same["inferred"], sign, n))
            by_sign["holds" if sign > 0 else "trip"] = dict(
                shared=round(same["p"], 12),
                complementary_other_arm=round(reflected["p"], 12),
                earlier=round(early["p"], 12),
                only_four=round(four["p"], 12),
                zero_and_one=round(zero["p"], 12),
                shared_log10=round(same["log10_ground_branch"], 6),
                transfer=round(same["transfer"], 12),
                early_transfer=round(early["transfer"], 12),
            )
        c = sum(phases) / (2 * coef.real)
        s = (phases[0] - phases[1]) / (2 * coef.imag)
        assert abs(c - cos(n / 16)) < 1e-10 and abs(s - sin(n / 16)) < 1e-10
        assert abs(sum(bare) / (2 * coef.real) - c) < 1e-10
        assert abs((bare[0] - bare[1]) / (2 * coef.imag) - s) < 1e-10
        report[str(n)] = dict(**by_sign, quadratures=[round(c, 10), round(s, 10)])
    return dict(contrast=[round(coef.real, 12), round(coef.imag, 12)], ages=report)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Assertions required")
    result = main()
    receipt = HERE / "witness.json"
    if receipt.exists():
        assert result == json.loads(receipt.read_text())
    print(json.dumps(result, indent=2))
