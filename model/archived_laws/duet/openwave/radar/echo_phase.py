"""Use a future return to predict the withheld phase reading on the crossing itself."""

from copy import deepcopy
from itertools import product
import json
from math import atan2, cos, cosh, hypot, log, sin
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from model.candidate_laws.duet.openwave.free_age import price_calibration
from model.candidate_laws.duet.openwave import work_phase
from . import release as lab
from .power import K, JOINT, near, replies, local_wait

OUT = Path(__file__).with_suffix(".json")


def reversal(sim, t):
    # Integrate out all later work and phase tags. Only the new single at 1
    # receives them. The restored carrier at 0 is upper on every such branch.
    back = deepcopy(sim)
    op = event(back, lab.A, int(t > 0))
    row, answers = back.compare(op, Branch((0, 0)))
    assert row["outcome"] == "odd" and list(back.load[:2]) == [1 + t, 1]
    assert not any(x["home"] == 0 for x in answers[2:])
    near(back.hands[0, :3], 0)
    p = K * answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
    return np.array([p, p * local_wait(back, 0, 1)])


def counts(sim, t):
    immediate, late = reversal(sim, t)
    preceding = []
    for bit in range(2):
        for other in range(2):
            clone = deepcopy(sim)
            op = event(clone, lab.A, bit)
            row, ans = clone.compare(op, Branch((other, 1)))
            assert row["outcome"] == "waiting"
            w = K * ans[0]["probabilities"][other] * ans[1]["probabilities"][1]
            preceding.append([w * reversal(clone, t)[0], w])
    # Diagnostic of a wrong normalization. Keep only the partner-ready branches
    # and restore the marginal probability that 1 waits at the first question.
    full = np.sum(preceding, axis=0)
    partial = np.sum(preceding[::2], axis=0)
    wrong = partial[0] * full[1] / partial[1]
    near(full[0], JOINT * immediate * local_wait(sim, 1, 1))
    return np.array([immediate, full[0], late, wrong])


def read(counters, t, z):
    immediate, preceding, late = counters[:3]
    ratio = (immediate - late) / (immediate - preceding / JOINT)
    return log(ratio / z) / (-2 * t * log(z))


def study(r, n, d, t, tag, z, extra=False):
    before, bills, word = lab.before_crossing(r, n, d, t, tag)
    if n == 0:
        for i, j, selected in ((0, 1, 4), (1, 0, tag)):
            cost, w = lab.crossed(before, i, j, (0, 0, 2, selected))
            bills.append(cost)
            word *= w
        assert bills == [1, -1]
        if extra:
            out, p, _ = lab.volume.operate(before, 0, 1, "load", (1, 0))
            assert out == "waiting"
            word *= p * 13 / 1200
    op = event(before, lab.A, int(t < 0))
    total = 0.0
    moved = 0.0
    stats = np.zeros(4)
    phase = np.zeros(5)
    returned = np.zeros(5)
    for seq, row, p, after in replies(before, op):
        total += p
        if after.load[1] != 1 + t:
            continue
        assert row["outcome"] == "odd" and after.load[0] == 1
        moved += p
        table = counts(after, t)
        stats += p * table
        returned[seq[-1]] += p * table[0]
        # Recover the detector label from the same history without conditioning on it.
        # The work outcomes are marginalized in both readers.
        phase[seq[-1]] += p
    near(total, 1.0)
    assert word * moved > 0
    phase /= moved
    returned /= returned.sum()
    if phase[0] + phase[3] > 1e-10:
        near(
            (returned[0] - returned[3]) / (returned[0] + returned[3]),
            (phase[0] - phase[3]) / (phase[0] + phase[3]),
        )
    stats /= moved
    near(np.sum(phase), 1.0)
    e = read(stats, t, z)
    near(e, -d * t * n)
    near(e * e, sum(bills))
    wrong = read([stats[0], stats[3], stats[2]], t, z)
    return dict(
        word=word * moved * 13 / 1200,
        timing=stats[:3].tolist(),
        signed=e,
        selective=wrong,
        tags=phase.tolist(),
        returned_only=float(returned[0] - returned[3]),
        contrast=float(phase[0] - phase[3]),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cal = price_calibration.verify()["calibration"]
    z = cal["upper"] / cal["upper_floor"]
    blank = {}
    data = {}
    b = log(cal["upper"] / cal["ground"])
    angle = work_phase.verify()["unit_angle"]
    for t in (1, -1):
        base, late = [study(40, 0, 1, t, 0, z, x)["contrast"] for x in (False, True)]
        quadrature = (late * cosh(b) / cosh(b / 2) - base * cos(b)) / sin(b)
        blank[str(t)] = dict(zero=base, extra_tick=late, quadrature=quadrature)
    for r, n, d, t in product((40, 48), (1, 2), (-1, 1), (-1, 1)):
        key = f"{r}_{n}_{d}_{t}"
        data[key] = study(r, n, d, t, 0, z)
    tests = []
    for key, row in data.items():
        baseline = blank[key.split("_")[-1]]
        theta = angle * row["signed"]
        forecast = baseline["zero"] * cos(theta) - baseline["quadrature"] * sin(theta)
        near(forecast, row["contrast"])
        row["prediction"] = forecast
        tests.append(key)
    # Recalibrate from two loop readings only after scoring the predictions.
    p = data["40_1_-1_1"]["contrast"]
    m = data["40_1_1_1"]["contrast"]
    c = (p + m) / (2 * blank["1"]["zero"])
    s = (m - p) / (2 * blank["1"]["quadrature"])
    near(hypot(c, s), 1.0)
    near(atan2(s, c), angle)
    controls = {}
    for tag in (3, 4):
        row = study(48, 2, 1, -1, tag, z)
        base = data["48_2_1_-1"]
        near(row["signed"], base["signed"])
        if tag == 3:
            near(row["timing"], base["timing"])
        near(row["contrast"], -base["contrast"] if tag == 3 else 0)
        controls[str(tag)] = row
    sensitivity = max(abs(r["selective"] - r["signed"]) for r in data.values())
    assert max(abs(r["returned_only"] - r["contrast"]) for r in data.values()) > 0.001
    assert sensitivity > 1e-4
    return dict(
        blank=blank,
        angle=angle,
        held=len(tests),
        data=data,
        controls=controls,
        max_selective_error=sensitivity,
    )


def verify():
    actual = collect()
    saved = json.loads(OUT.read_text())
    if not same(actual, saved):
        raise ValueError("Return and phase comparison changed")
    for label, row in actual["data"].items():
        np.testing.assert_allclose(
            row["word"], saved["data"][label]["word"], atol=0, rtol=2e-10
        )
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
