"""Spend first at matched prices and count the next refund opportunity."""

from itertools import product
import json
from math import exp
import numpy as np

from ... import candidate as law
from ...quantum.instrument import event


def question(sim, op, *replies):
    row, answers = sim.compare(op, recorded_choices=[dict(answer=x) for x in replies])
    probability = 1.0
    for a in answers:
        labels = {"readiness": ("ready", "wait"), "work": law.LEVELS, "phase": range(5)}
        a["probability"] = a["probabilities"][labels[a["kind"]].index(a["answer"])]
        assert a["probability"] > 0
        probability *= a["probability"]
    return row, answers, probability


def case(owner, sign, initial, tag, work):
    other = 11 - owner
    load = np.ones(20, int)
    load[owner] += sign
    s = law.ExponentialRepair(load, *law.graph())
    s.hands[:] = np.eye(5)[4]
    s.hands[other] = np.eye(5)[initial]
    s.reserve2[:] = 6
    s.reserve2[[3, 8]] = 7
    s.energy2 = s.total()
    hold = event(s, (3, 8), int((owner == 3) == (sign == 1)))
    move = event(s, (3, 8), 1 - hold.choice)
    # Matched extra waits on each side, before and after the hold.
    before = []
    for op, marks in [
        (hold, ("ready", "wait")),
        (hold, ("ready", "ready")),
        (move, ("wait", "ready")),
    ]:
        row, _, p = question(s, op, *marks)
        assert row["before"] == row["after"]
        before.append(p)
    row, answers, _ = question(s, move, "ready", "ready", work, tag)
    assert row["after"]["reserve2"] == [6, 6] and s.load[owner] == 1
    assert answers[-1]["home"] == owner and answers[-2]["home"] == owner
    before.append(answers[0]["probability"] * answers[1]["probability"])
    mass = answers[-2]["probability"] * answers[-1]["probability"]
    # Sum out the output meters of the refund. A positive branch
    # suffices to check the actual debit and the two reply probabilities.
    row, answers, _ = question(s, hold, "ready", "ready", 3, 4)
    assert row["after"]["reserve2"] == [7, 7] and s.load[owner] == 1 + sign
    return before, mass, answers[0]["probability"] * answers[1]["probability"]


def verify():
    fast = exp((law.GAMMA - 3) / 16)
    slow = exp(-3 / 16)
    estimates = {3: fast * (fast + slow) / 2, 4: fast**2}
    ref = None
    count = 0
    for owner, sign, initial in product((3, 8), (-1, 1), (3, 4)):
        total = mean = 0.0
        for work, tag in product(law.LEVELS, (0, 3) if initial == 3 else (4,)):
            before, mass, answer = case(owner, sign, initial, tag, work)
            if ref is None:
                ref = before
            np.testing.assert_allclose(before, ref, atol=2e-13, rtol=0)
            total += mass
            mean += mass * answer
            count += 1
        assert abs(total - 1) < 2e-13 and abs(mean - estimates[initial]) < 2e-13
    return dict(branches=count, refund=estimates, change=estimates[4] - estimates[3])


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
