"""Two passive gate records of one displacement. See SPLIT.md."""

from functools import lru_cache
from itertools import product
import json
from math import log10, pi, prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, WORK
from ..receipts import same
from .dipole import ORIENTED
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ARMS = ((1, 5, 19, 2), (4, 7, 17, 3))
FACE = d.Opportunity("face", 0, 0)


def settings(sim, one_source, returning):
    """Sum over every interleaving of the two disjoint lists after the common marker."""
    words = []
    for i, j, k, r in ARMS:
        contacts = [(i, j), (j, k), (i, j), (r, i), (i, j)]
        if returning:
            contacts.append((i, j))
        words.append(contacts)
    n = len(words[0])
    left, right = words

    @lru_cache(None)
    def suffix(a, b):
        if (a, b) == (n, n):
            return 1
        remaining = {h for pair in left[a:] + right[b:] for h in pair}
        step = ORIENTED / touch(sim, remaining)
        return step * ((suffix(a + 1, b) if a < n else 0) + (suffix(a, b + 1) if b < n else 0))

    all_homes = {0}.union(*ARMS)
    marker = d.OFFER_WEIGHTS[1] / 60 / float(touch(sim, all_homes))
    first = float(ORIENTED / touch(sim, all_homes)) ** 2 if one_source else 1
    return first * marker * float(suffix(0, 0))


def ticket(sim, i, j, sign):
    # For the same settings on an empty arm, the exchange is quiet.
    return event(sim, sorted((i, j)), int((i < j) == (sign < 0)))


def return_probability(sim, i, j, incoming):
    """Independent prediction for phase 0 after a return, conditional on work tag 3."""
    op = ticket(sim, j, i, 1)
    assert i < j and op.choice == 1
    _, amplitudes = sim.readiness_amplitudes(sim.store_levels(i))
    single = d.basis(i)[:, 0] * amplitudes[0]
    single = d.pulse(int(sim.mesh.port[op.index]), pi / 6) @ single
    link = np.exp(1j * incoming * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3)
    ray = WORK[2] @ (single * link)
    return float(abs(np.vdot(d.basis(j)[:, 0], ray)) ** 2 / np.vdot(ray, ray).real)


def paid(row):
    return (sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])) / 2


def trial(graph, pattern, sign, q2, match_prices=False):
    loads = np.ones(20, int)
    one = sum(pattern) == 1
    loads[[2, 3]] += 1
    if one:
        loads[0] += sign
    elif sum(pattern) == 2:
        loads[[1, 4]] += sign
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[[2, 3]] = q2 + 1
    if match_prices:
        sim.reserve2[[19, 17]] += 1
    sim.energy2 = sim.total()
    start = sim.reserve2.copy()
    ticks = np.zeros(20, int)
    log_weight = 0.0
    undo = []

    def ask(op, key, outcome, keep=None):
        nonlocal log_weight
        row, read = sim.compare(op, Branch(key))
        assert row["outcome"] == outcome
        for h, index in zip(sim.actors(op), key[: len(sim.actors(op))], strict=True):
            ticks[h] += int(index == 0)
        log_weight += log10(
            prod(a["probabilities"][k] for a, k in zip(read[:keep], key[:keep], strict=True))
        )
        return row, read

    def forward(i, j, s, active=True):
        key = (0, 0, 2, 4) if active else (0, 0)
        row, _ = ask(ticket(sim, i, j, s), key, "odd" if active else "quiet")
        if active:
            assert paid(row) == 1
            undo.append((j, i, s))

    if one:
        if pattern[0]:
            forward(0, 1, sign)
            forward(0, 4, sign, False)
        else:
            hold, _ = ask(ticket(sim, 0, 1, -sign), (0, 0), "odd")
            assert hold["before"] == hold["after"]
            forward(0, 4, sign)
    ask(FACE, (0,) * 5, "stable")
    gates = []
    selected = 0.0
    reverse_reads = []
    for active, (i, j, k, r) in zip(pattern, ARMS, strict=True):
        forward(i, j, sign, active)
        forward(j, k, sign, active)
        ask(event(sim, (i, j), 0), (1, 1), "waiting")
        forward(r, i, 1)
        assert sim.reserve2[i] == q2 and sim.reserve2[j] >= 9
        if match_prices:
            assert sim.reserve2[j] == 38
        assert sim.load[k] == 1 + sign * active
        assert sim.load[i] == 2 and sim.load[j] == 1
        # Score BOTH answers. Select no terminal phase or work label for the admission test.
        expected = 1 + 2 * active * sign
        admitted = q2 >= d.MINIMUM2 + expected
        out = ticket(sim, i, j, 1)
        key = (0, 0, 2, 0) if admitted else (0, 0)
        row, read = ask(out, key, "odd" if admitted else "insufficient_reserve", keep=2)
        assert (sim.load[j] == 2) == admitted
        if admitted:
            assert paid(row) == expected and read[3]["home"] == i
            selected += log10(read[2]["probabilities"][2] * read[3]["probabilities"][0])
        else:
            assert row["before"] == row["after"]
        gates.append(
            dict(ticks=ticks[[i, j]].tolist(), moved=admitted, work=paid(row) if admitted else None)
        )

    log_hit = log_weight + log10(settings(sim, one, False))
    # Restore the just-tested crossing mathematically to locate the prior cut.
    # Both probe entries are internal to R. Only the two outer gates changed.
    region = np.arange(5)
    post = int(sum(sim.initial[region] - sim.load[region]))
    prior = post - sum(g["moved"] for g in gates)
    assert prior == sign * sum(pattern)
    assert post == -int(sum(sim.divergence[region] @ sim.electric))
    for u, v in [(0, 6), (2, 9), (3, 8)]:
        assert sim.electric[event(sim, (u, v), 0).index] == 0
    if q2 == 9:
        inferred = [(g["work"] - 1) / 2 for g in gates]
        assert inferred == [sign * a for a in pattern]
        # Reverse each probe. Work tag 3 is specified. Include every phase outcome.
        for active, (i, j, k, r) in zip(pattern, ARMS, strict=True):
            estimate = return_probability(sim, i, j, -1 - active * sign)
            row, read = ask(ticket(sim, j, i, 1), (0, 0, 2), "odd", keep=3)
            assert paid(row) == -1 - 2 * active * sign and read[3]["home"] == j
            observed = read[3]["probabilities"][0]
            assert abs(observed - estimate) < 1e-12
            reverse_reads.append(observed)
        log_return = log_weight + selected + log10(settings(sim, one, True))
        # Witness of a positive extension only. No selections on this extension enter the scores.
        for j, i, s in reversed(undo):
            row, _ = sim.compare(ticket(sim, j, i, s), Branch((0, 0)))
            assert row["outcome"] == "odd" and paid(row) == -1
        assert np.array_equal(sim.load, loads) and not sim.electric.any()
        assert np.array_equal(sim.reserve2, start)
    return dict(
        pattern=list(pattern),
        sign=sign,
        price=q2 / 2,
        gates=gates,
        log10_offered=log_hit,
        phase_zero=reverse_reads,
        log10_return=log_return if reverse_reads else None,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    # Calibrate a hypothetical half-strength response by extending ONLY the
    # input to the comparison. The frozen source has no half-valued edge.
    reference = d.ExponentialRepair(np.ones(20, int), *graph)
    half_phase = [return_probability(reference, i, j, -1.5) for i, j, _, _ in ARMS]
    half_moves = [int(q2 >= d.MINIMUM2 + 2) * 2 for q2 in (7, 8, 9)]
    cases = []
    for sign, price in product((1, -1), (7, 8, 9)):
        left, right, empty, both = [
            trial(graph, p, sign, price) for p in [(1, 0), (0, 1), (0, 0), (1, 1)]
        ]
        assert [g["ticks"] for g in left["gates"]] == [g["ticks"] for g in right["gates"]]
        for row in (left, right, empty, both):
            if sign > 0 and price < 9:
                assert sum(g["moved"] for g in row["gates"]) == 2 - sum(row["pattern"])
            else:
                assert all(g["moved"] for g in row["gates"])
            cases.append(row)

    positive = [r for r in cases if r["sign"] == 1 and r["price"] == 4.5]
    left, right, empty, both = positive
    off = np.array(empty["phase_zero"])
    on = np.array(both["phase_zero"])
    assert np.all((off - half_phase) * (on - half_phase) < 0)
    for row in (left, right):
        np.testing.assert_allclose(
            row["phase_zero"], np.where(row["pattern"], on, off), atol=1e-12, rtol=0
        )
    # The posterior includes the actual marker, both phase selections,
    # all readiness probabilities and the work-tag selections on return.
    weights = np.array([10 ** r["log10_return"] for r in (left, right)])
    probabilities = weights / weights.sum()
    zero = np.array([r["phase_zero"] for r in (left, right)])
    marginal = probabilities @ zero
    both_zero = float(probabilities @ zero.prod(axis=1))
    covariance = both_zero - prod(marginal)
    independent = -prod(probabilities) * prod(on - off)
    assert abs(covariance - independent) < 1e-12 and abs(covariance) > 1e-6
    # Withhold the shared history. Take the left and right reports from
    # separate positive one-route trials with the same price and clocks.
    matched = [trial(graph, pattern, 1, 9, match_prices=True) for pattern in [(1, 0), (0, 1)]]
    assert matched[0]["gates"][0]["ticks"] == matched[1]["gates"][1]["ticks"] == [5, 3]
    np.testing.assert_allclose([r["phase_zero"] for r in matched], zero, atol=1e-12, rtol=0)
    crossed = dict(prices=[4.5, 19], cases=matched)
    for prefix in ("offered", "return"):
        mass = np.array([10 ** row[f"log10_{prefix}"] for row in matched])
        mass /= mass.sum()
        totals = dict.fromkeys((2, 4, 6), 0.0)
        passed_zero = 0.0
        for a, b in product(range(2), repeat=2):
            payment = int(matched[a]["gates"][0]["work"] + matched[b]["gates"][1]["work"])
            assert (payment == 4) == (a == b)
            totals[payment] += float(mass[a] * mass[b])
            if payment == 4:
                passed_zero += mass[a] * mass[b] * zero[a, 0] * zero[b, 1]
        assert abs(totals[4] - mass @ mass) < 1e-12
        crossed[prefix] = dict(left_weight=float(mass[0]), work_2_4_6=list(totals.values()))
        if prefix == "return":
            crossed[prefix]["both_zero_given_pass"] = float(passed_zero / totals[4])
            crossed[prefix]["both_zero_shared"] = float(mass @ zero.prod(axis=1))
    return dict(
        separate_departures=crossed,
        changed_half_moves=half_moves,
        changed_half_phase=half_phase,
        left_weight=float(probabilities[0]),
        marginal=marginal.tolist(),
        both_zero=both_zero,
        covariance=float(covariance),
        cases=cases,
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text())):
        raise ValueError("Two-gate comparison changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
