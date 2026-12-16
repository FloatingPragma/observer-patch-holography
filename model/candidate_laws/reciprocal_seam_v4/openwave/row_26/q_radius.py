"""Bound the conformal response across every radius using the measured transfers."""

import json
from fractions import Fraction as F
from math import log, pi, sqrt
from pathlib import Path

from . import q_release as q

OUT = Path(__file__).with_suffix(".json")


def survey():
    p, h, panel, indices = q.apparatus()
    g = p.chart
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    sender = g.index[tap]
    profile = [F()] * len(g.area)
    trials = []
    for i, sign in zip(indices, [-1, 1, 1, -1], strict=True):
        state = q.fb.step(g, (q.sharp(h, panel, i, False), [F()] * len(g.area)))
        for j in range(len(g.area)):
            profile[j] += F(81 * sign, 2) * q.fb.density(g, j, state)
        trials.append(q.probes(g, sender, state))
    assert all(t == trials[0] for t in trials)
    v = {g.index[t["send"]]: t["transfer"] for t in trials[0]}
    assert set(v) == {j for _, j in q.perimeter(g, sender)}
    assert all(a > 0 for a in v.values())
    assert sum(profile) == 0 and {j for j, m in enumerate(profile) if m} == {
        *v,
        sender,
    }
    return p.faces["runs"]["level202-r3000"], sender, trials[0], v, profile


def report():
    digest, sender, probes, v, profile = survey()
    dual = sum(profile[i] ** 2 / vi for i, vi in v.items())
    travel = sum(abs(profile[i]) for i in v)
    positive = sum(max(m, 0) for m in profile)
    # E = Z hbar / N times the reported action in units of 1/8748.
    demand = 8748 * log(2) / (2 * pi)
    cost = demand**2 / dual
    return {
        "manifest": digest,
        "sender": sender,
        "slope_times_8748": {str(i): m for i, m in enumerate(profile) if m},
        "probes_on_each_word": probes,
        "pilot_weights": {str(i): a for i, a in v.items()},
        "sum_m2_over_v": dual,
        "absolute_neighbour_changes": travel,
        "positive_changes": positive,
        "at_unit_action": {
            "required_maximum_range_over_cN_at_least": demand / travel,
            "required_weighted_square_at_least": cost,
            "flat_radius_over_cN_at_least": 2 * demand / positive,
            "extra_rms_over_cN_for_orthogonal_lift_at_least": sqrt(
                (cost - 4) / sum(v.values())
            ),
            "optical_source": {
                str(dim): {
                    "maximum_slope_nats": 2 * pi * sqrt(2 * dim * dual) / 8748,
                    "required_action_factor_at_least": sqrt(cost / (2 * dim)),
                }
                for dim in (2, 3)
            },
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
