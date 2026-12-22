"""Price, pulse and score calibration before the free triplet phase test."""

from copy import deepcopy
import json
from math import exp, log
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave import loop, return_calibration
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def opening(sign):
    load = np.ones(20, int)
    load[0], load[1] = 1 + sign, 1 - sign
    sim = law.ExponentialRepair(load, *law.graph())
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    sim.reserve2[:] = 6
    sim.reserve2[[0, 4, 6]] = 7
    sim.energy2 = sim.total()
    sim.check()
    return sim


def next_ready(sim, home):
    # The local bit precedes any action and is independent of the setting.
    # A representative next question gives its marginal, both answers kept.
    op = law.Opportunity("face", 0, 0)
    _, a = deepcopy(sim).compare(op, Branch((1,) * 5))
    return next(x["probabilities"][0] for x in a if x["home"] == home)


def gain(rec):
    return (sum(rec["after"]["reserve2"]) - sum(rec["before"]["reserve2"])) / 2


def payments(sign):
    # Either approved first contact. Measure a blank seam independently.
    costs = []
    for j in (4, 6, 1):
        sim = opening(sign)
        r, _ = sim.compare(loop.move(sim, 0, j, sign), Branch((0, 0)))
        assert r["before"]["electric"] == [0] and r["after"]["electric"] == [-sign]
        assert r["outcome"] == ("strict" if j == 1 else "odd")
        costs.append(gain(r))
        if j != 1:
            u, _ = sim.compare(loop.move(sim, j, 0, sign), Branch((0, 0)))
            assert gain(u) == -gain(r) and u["after"]["electric"] == [0]
    assert costs[0] == costs[1]
    return costs


def control(sign, shift):
    """Positive histories on the same opening. Move only reserve after mixing."""
    sim = opening(sign)
    ops = [event(sim, (0, 6), int(sign == 1))]
    if shift:
        ops.append(event(sim, (0, 4), int(shift > 0), "reserve"))
    if shift == 2:
        ops.append(event(sim, (0, 6), 1, "reserve"))
    chance = 1.0
    for i, op in enumerate(ops):
        r, a = sim.compare(op, Branch((0, 0)))
        assert r["outcome"] == ("transferred" if i else "odd")
        if not i:
            assert r["after"] == r["before"]
        chance *= a[0]["probabilities"][0] * a[1]["probabilities"][0]
    op = loop.move(sim, 0, 1, sign)
    yields = np.zeros(5)
    for work in range(3):
        r, a = deepcopy(sim).compare(op, Branch((0, 0, 2, work)))
        assert r["outcome"] == "strict" and gain(r) == 1
        assert a[3]["home"] == a[5]["home"] == 1
        yields += a[3]["probabilities"][work] * np.array(a[5]["probabilities"])
    chance *= a[0]["probabilities"][0] * a[1]["probabilities"][0]
    assert abs(yields.sum() - 1) < 1e-12 and yields[4] < 1e-20
    rates = []
    for k in range(4):
        assert yields[k] > 0
        trial = deepcopy(sim)
        # Terminal outputs factor. Every work branch has the same sharp
        # state at 1 given its phase tag, regardless of the other output.
        rec, a = trial.compare(op, Branch((0, 0, 2, 1, 4, k)))
        assert a[-1]["answer"] == k
        rates.append(next_ready(trial, 1))
        if shift == -1:
            # Both neutral outputs have price 3.5. Phase 4 at 0 is
            # a sharp upper control for the two mixed tags at 1.
            assert rec["after"]["reserve2"] == [7, 7]
            upper = next_ready(trial, 0)
    if shift == -1:
        initial = opening(sign)
        assert abs(upper - next_ready(initial, 4)) < 1e-12
        for k in (0, 3):
            assert abs(2 * rates[k] - upper - next_ready(initial, 0)) < 1e-12
    return dict(
        sign=sign,
        Q=rec["after"]["reserve2"][1] / 2,
        admitted=chance,
        tag_weights=yields[:4].tolist(),
        next_ready=rates,
    )


def predicted(cal, tag, price, energy=None):
    g, d = cal["ground"], cal["upper"]
    E = cal["per_sign"] if energy is None else energy
    b = cal["slope"]
    base = [(g + d) / 2, g * exp(b * E), g * exp(b * E), (g + d) / 2, d]
    return base[tag] * exp(b * (3.5 - price))


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    sim = opening(1)
    g, d, f = [next_ready(sim, h) for h in (0, 4, 1)]
    b = 2 * log(f / d)
    # A single paid half retests the slope at each home separately.
    paid, _ = sim.compare(event(sim, (0, 4), 1, "reserve"), Branch((0, 0)))
    assert paid["after"]["reserve2"] == [8, 6]
    assert abs(next_ready(sim, 4) - f) < 1e-12
    assert abs(2 * log(g / next_ready(sim, 0)) - b) < 1e-12
    bills = payments(1)
    assert bills == payments(-1)
    E = (bills[2] - bills[0]) / 2
    # Separately calibrated lower-to-upper phase. Only detector means
    # from the refund-free panel enter the recurrence.
    blank = return_calibration.verify()["panels"][0]["blank"]
    delta = return_calibration.infer(blank["contrasts"][:4])[1]
    conversion = delta / log(d / g)
    cal = dict(
        ground=g,
        upper=d,
        upper_floor=f,
        slope=b,
        gains=bills,
        per_sign=E,
        upper_step=delta,
        conversion=conversion,
        predicted_step=conversion * b * E,
    )
    controls = [control(sign, k) for sign in (1, -1) for k in (-1, 0, 1, 2)]
    for c in controls:
        q = c["Q"]
        for tag, p in enumerate(c["next_ready"]):
            assert abs(p - predicted(cal, tag, q)) < 1e-12
        for tag in (1, 2):
            x = c["next_ready"][tag]
            gap = q - 3.5 + log(x / g) / b
            assert abs(gap - E) < 1e-12
            if q == 3.5 + E:
                assert abs(x - g) < 1e-12
            for wrong in (0, 2):
                assert abs(x - predicted(cal, tag, q, wrong)) > 0.045
    return dict(calibration=cal, controls=controls)


def verify():
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    result = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    print(result["calibration"])
    for r in result["controls"]:
        print(
            r["sign"],
            r["Q"],
            r["next_ready"],
            r["admitted"],
            sum(r["tag_weights"][1:3]),
        )
