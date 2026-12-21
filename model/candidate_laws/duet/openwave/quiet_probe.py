"""Read ring direction with a stationary single and a payment receiver."""

from copy import deepcopy
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from .ring_gate import prepare

RECEIPT = Path(__file__).with_suffix(".json")


def records(sim, op):
    for key in product(range(2), repeat=2):
        branch = deepcopy(sim)
        row, reports = branch.compare(op, Branch(key))
        assert len(reports) == 2
        p = prod(r["probabilities"][i] for i, r in zip(key, reports, strict=True))
        yield branch, key, row, p


def marginal(sim, op, home):
    i = sim.actors(op).index(home)
    assert op.kind == "reserve"
    return sum(w for _, key, _, w in records(sim, op) if key[i] == 0)


def calibration(graph, home, sign):
    """A quiet rotation on blank singles, independent of the ring preparation."""
    rates = []
    for level in (0, 1, 4):
        sim = d.ExponentialRepair(np.ones(20, int), *graph)
        sim.reserve2[home] = 37
        sim.energy2 = sim.total()
        sim.hands[:] = np.eye(5)[4]
        sim.hands[home] = np.eye(5)[level]
        op = event(sim, [home, 18], 0, "reserve")
        rates.append(marginal(sim, op, home))
        if level == 0:
            turn = event(sim, [home, 18], int(sign < 0))
            row, _ = sim.compare(turn, Branch([0, 0]))
            assert row["outcome"] == "quiet"
            turned = marginal(sim, op, home)
    p0, p1, upper = rates
    return dict(
        ready=rates,
        turned=turned,
        mixing=(turned - p0) / (p1 - p0),
        paid_ready=marginal(sim, op, 18),
    )


def observe(sim, home, sign, tag, allowed, calibration):
    peer = 2 if home == 9 else 3
    hold = event(sim, [home, 18], int(sign < 0))
    payment = event(sim, [peer, home], 1, "reserve")
    p0, _, upper = calibration["ready"]
    partner = marginal(sim, event(sim, [home, 18], 0, "reserve"), 18)
    base = upper if tag == 4 else (p0 + upper) / 2
    shifted = calibration["turned"] if allowed else p0
    conditional = upper if tag == 4 else (p0 * shifted + upper**2) / (p0 + upper)
    unconditional = base if tag == 4 else base + partner * p0 * (shifted - p0) / 2

    table = np.zeros((2, 2))
    both = np.zeros_like(table)
    for mid, ready, row, p in records(sim, hold):
        assert row["before"] == row["after"]
        if ready == (0, 0):
            assert row["outcome"] == ("odd" if allowed else "insufficient_reserve")
        else:
            assert row["outcome"] == "waiting"
        for _, replies, bill, q in records(mid, payment):
            assert bill["before"]["reserve2"] == [38, 37]
            if replies == (0, 0):
                assert bill["outcome"] == "transferred"
                assert bill["after"]["reserve2"] == [39, 36]
            else:
                assert bill["before"] == bill["after"]
            table[replies] += p * q
            if ready == (0, 0):
                both[replies] += p * q
    assert abs(table.sum() - 1) < 1e-12 and abs(both.sum() - base * partner) < 1e-12
    both /= both.sum()
    for actual, predicted in ((both, conditional), (table, unconditional)):
        assert abs(actual[:, 0].sum() - predicted) < 1e-12
        assert abs(actual[0, 0] - predicted * calibration["paid_ready"]) < 1e-12
    return dict(
        allowed=allowed,
        first_both=base * partner,
        next_ready_given_both=float(both[:, 0].sum()),
        next_ready=float(table[:, 0].sum()),
        received=float(table[0, 0]),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    cases = []
    for sign in (1, -1):
        cal = {str(h): calibration(graph, h, sign) for h in (8, 9)}
        paired = []
        for price, tag in ((8, 0), (8, 3), (8, 4), (9, 0)):
            trials = []
            for direction in (1, -1):
                sim, ledger = prepare(graph, direction, price, sign, single_tag=tag)
                if direction == 1:
                    blank = ledger
                assert ledger == blank
                trials.append(
                    {
                        str(h): observe(
                            sim,
                            h,
                            sign,
                            tag,
                            price == 9 or (direction == 1) == (h == 9),
                            cal[str(h)],
                        )
                        for h in (8, 9)
                    }
                )
            delta = {
                h: trials[0][h]["received"] - trials[1][h]["received"]
                for h in ("8", "9")
            }
            assert abs(delta["8"]) < 1e-12
            if price == 8 and tag != 4:
                assert delta["9"] > 6e-5
            else:
                assert abs(delta["9"]) < 1e-12
            paired.append(
                dict(halves=price, tag=tag, orientations=trials, difference=delta)
            )
        cases.append(dict(calibration=cal, cases=paired))
    assert same(*cases)
    assert same(
        cases[0]["cases"][0]["orientations"], cases[0]["cases"][1]["orientations"]
    )
    return cases[0]


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Stationary response changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
