"""Exterior-only colour histories against the measured pair entropy slope."""

from math import exp, log
import json
from pathlib import Path

import numpy as np

from . import patch_charge as c

OUT = Path(__file__).with_suffix(".json")


def repeats(rho, gates, holder):
    """Fresh copies for each delay. Keep all three colours, including all changes."""
    masks = [np.diag([int(word[holder] == k) for word in c.a.WORDS]) for k in (1, 2, 3)]
    sweep = gates[1] @ gates[0]
    values = []
    for delay in (2, 4, 6):
        f = np.linalg.matrix_power(sweep, delay // 2)
        values.append(sum(c.a.mean(f @ p @ rho @ p @ f.conj().T, p) for p in masks))
    return values


def exterior(four, six):
    u, v = four - 49 / 80, six - 181 / 320
    p = (-616 * u + 416 * v) / 211
    m = (-2720 * u + 960 * v) / 633
    s = 1 - m
    left = (c.HIGH * m - p) / c.R
    h = (p - c.LOW * m) / c.R
    assert min(s, left, h) > 0
    low = log((s / 10) / (left / 8))
    high = log((s / 10) / (h / 8))
    rate = (low + high) / 2
    return dict(
        inferred_weights=[s, left, h],
        expected_repeat_two=(3 - p) / 4,
        gains=[low / (2 * c.LOW), high / (2 * c.HIGH)],
        log_ratio=rate,
        odd_weight=exp(-rate),
        predicted_inner_odd=1 / (1 + 2 * exp(rate)),
    )


def trial(w, branches, gates):
    rho = sum(t * b for t, b in zip(w, branches, strict=True))
    data = []
    for index in (0, 2):
        two, four, six = repeats(rho, gates, index)
        result = exterior(four, six)
        pair = c.a.pair(rho, index // 2)
        inner = c.a.mean(pair, c.a.ODD)
        data.append(
            dict(
                outside=c.a.NAMES[index],
                repeat_4_6=[four, six],
                held_repeat_2=two,
                exterior=result,
                held_inner_odd=inner,
                remaining_entropy_slope=c.slope(inner) - result["log_ratio"],
            )
        )
    return data


def run():
    chart = c.a.check_chart()
    gates = c.a.layer_matrices()
    f, *_ = c.d.setup(gates)
    branches = list(c.d.branches(f))
    s, w = c.prepare()
    rival = w + 0.1 * np.array([c.R, -c.HIGH, c.LOW])
    return dict(
        source=chart,
        reference=trial(w, branches, gates),
        same_pairs=trial(rival, branches, gates),
        bare_exclusion_residual=s - log(9 / 8),
        near_count_residual=s - log(26 / 15),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
