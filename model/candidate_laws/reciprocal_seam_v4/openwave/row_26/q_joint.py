"""Simultaneous entropy derivatives about two receivers and a shared energy test."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import log, pi, sqrt
from pathlib import Path

from . import q_variance as v

OUT = Path(__file__).with_suffix(".json")
BK = (1597177784, 1597177787)
SLOPE = [F(-1, 2), F(1, 2), F(1, 2), F(-1, 2)]


def slopes(g, starts, tap):
    states = []
    for start in starts:
        a = (start, [F()] * len(g.area))
        e, z = v.qw.q.fb.step(g, a)
        de = defaultdict(F, {k: e[k] - start[k] for k in set(e) | set(start)})
        states.append((a, (e, z), (de, z)))
    shifts = []
    for n in range(3):
        assert all(
            sum(w * state[n][0][key] for w, state in zip(SLOPE, states, strict=True))
            == 0
            for key in set().union(*(t[n][0] for t in states))
        )
        assert all(
            sum(w * state[n][1][i] for w, state in zip(SLOPE, states, strict=True)) == 0
            for i in range(len(g.area))
        )
        shifts.append(
            [
                81
                * sum(
                    w * v.qw.q.fb.density(g, i, state[n])
                    for w, state in zip(SLOPE, states, strict=True)
                )
                for i in range(len(g.area))
            ]
        )
    before, now, step = shifts
    assert not any(before) and sum(now) == 0 and sum(step) == 72 and min(step) == 0

    def digits(key, mult):
        a, b, c, d = (state[1][0][key] for state in states)
        mu = (a + b + c + d) / 4
        return [mult * (x - mu) for x in (a, b, c, d)]

    assert digits(tap, F(9, 2)) == [0, 1, -1, 0] and digits(BK, F(9, 4)) == [
        1,
        0,
        0,
        -1,
    ]
    return {
        str(i): [m, n] for i, (m, n) in enumerate(zip(now, step, strict=True)) if m or n
    }


def report():
    p, starts, tap, *_ = v.survey()
    runs = [slopes(p.chart, launch, tap) for launch in starts.values()]
    assert all(row == runs[0] for row in runs)
    responses = {
        "two_dimensional_trace": sqrt(4 * 30528),
        "three_dimensional_trace": sqrt(6 * 30528),
        "localized_pair_bound": 204,
    }
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "tested": list(starts),
        "Q": tap,
        "BK": BK,
        "face_slope_at_1_and_difference_times_8748": runs[0],
        "minimum_max_error_nats_at_unit_transfer": {
            key: log(2) - 2 * pi * x / 8748 for key, x in responses.items()
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
