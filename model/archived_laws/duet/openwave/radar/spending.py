"""Calibrate the energy scale of a stationary clock from a random payment direction."""

from copy import deepcopy
import json
from math import exp, log, sqrt
from pathlib import Path
import sys

from flint import ctx, arb
import numpy as np

from .. import pair_energy
from ...receipts import same
from . import bounds, generate, memory, one_tick

OUT = Path(__file__).with_suffix(".json")


def branch_test():
    """Force both recorded choices from the same prefix and replay the next detector."""
    sim = generate.opening(2)
    _, addresses, kinds, sides = generate.table()
    offered = (addresses == 2).any(axis=1) & (kinds == "reserve")
    pairs = addresses[offered, :2]
    assert offered.sum() == 12
    assert np.count_nonzero(pairs[np.arange(12), sides[offered]] == 2) == 6
    before = {}
    cases = {
        "lower_0": np.eye(5)[0],
        "lower_1": np.eye(5)[1],
        "upper": np.eye(5)[3],
        "coherent": np.array([1, 1j, 1, 0, 0]) / sqrt(3),
    }
    for label, vector in cases.items():
        sim.hands[2] = vector
        for h in (1, 3, 9):
            data = []
            for outgoing in (False, True):
                donor = 2 if outgoing else h
                bit = int(donor == max(h, 2))
                trial = deepcopy(sim)
                event, accept = pair_energy.compare(
                    trial, "reserve", 2, h, bit, pair_energy.BOTH
                )
                assert event["outcome"] == (
                    "transferred" if outgoing else "empty_reserve"
                )
                assert (
                    trial.reserve2[2] == 7 - outgoing
                    and trial.reserve2[h] == 6 + outgoing
                )
                # Next shared load question as a comparison branch. Sum the partner's replies.
                yes = 0
                for other in ("ready", "wait"):
                    labels = ("ready", other) if 2 < h else (other, "ready")
                    _, p = pair_energy.compare(deepcopy(trial), "load", 2, h, 0, labels)
                    if other == "ready":
                        joint = p
                    yes += p
                data.append((accept, yes, trial.hands[2], joint))
            assert abs(data[0][0] - data[1][0]) < 1e-14
            np.testing.assert_allclose(data[0][2], data[1][2], rtol=0, atol=1e-15)
            block, paid = (x[1] for x in data)
            assert abs(2 * log(paid / block) - 1 / 16) < 1e-14
            assert abs(data[0][3] - data[1][3]) < 1e-14
            row = dict(blocked=block, paid=paid, accept=data[0][0], joint=data[0][3])
            if label in before:
                assert same(row, before[label])
            before[label] = row
    return before


def visits():
    start, trace, loops, _, entry = memory.payment_maps(True)
    _, _, _, projectors = bounds.geometric()
    floor, _ = bounds.filters(projectors, 0)
    holding, _ = bounds.filters(projectors, 1)
    d = ((arb(5).sqrt() - 3) / 32).exp()
    result = {}
    for previous in ("", "5", "55", "555"):
        arrival = entry * memory.after(previous, start, loops)
        selected = holding * arrival

        def weight(x):
            return memory.value((trace * x)[0, 0])

        norm = weight(selected)
        per_direction = 6 * d * norm / (165 * weight(arrival))
        blocked = weight(holding * selected) / norm
        paid = weight(floor * selected) / norm
        assert paid - blocked > arb("0.0255")
        assert abs(2 * (paid / blocked).log() - arb(1) / 16) < arb("1e-80")
        result[previous] = dict(
            per_direction=memory.decimal(per_direction, 20),
            paid=memory.decimal(paid, 20),
            blocked=memory.decimal(blocked, 20),
        )
    return result


def infer(row, short):
    """Use only the recorded price difference, observed rates and inferred phase."""
    paid, blocked = (float(row[name]) for name in ("paid", "blocked"))
    slope = log(paid / blocked) / 0.5
    return dict(
        per_unit=slope,
        gap=float(short["log_ratio"]) / slope,
        angle_per_unit=float(short["step"]) * slope / float(short["log_ratio"]),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(384):
        rows = visits()
    short = one_tick.verify()["short"]
    for row in rows.values():
        scale = infer(row, short)
        assert abs(scale["gap"] - 1) < 1e-12
        assert abs(scale["angle_per_unit"] - 1 / 16) < 1e-12
    n = 80000
    eps = sqrt(log(400) / (2 * n))
    minimum = exp(-7 / 32) * (exp(1 / 32) - 1)
    assert minimum > 0.0255 > 4 * eps
    return dict(
        replay=branch_test(),
        visits=rows,
        calibration=infer(rows["5"], short),
        precision=dict(n=n, error=eps, minimum=minimum),
    )


def verify():
    report = collect()
    if not same(report, json.loads(OUT.read_text())):
        raise ValueError("Changed payment calibration")
    return report


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["calibration"])
