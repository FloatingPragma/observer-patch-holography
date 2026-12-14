"""How much generalized entropy can remain above a measured reference?"""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, root
from scipy.special import logsumexp, softmax

from . import boundary_signals as sig

OUT = Path(__file__).with_suffix(".json")


def deficit(p, d, area):
    """Excess of the log partition over generalized entropy at p."""
    logw = np.log(d) + area
    return float(logsumexp(logw) + p @ (np.log(p) - logw))


def optimize(p, d, records):
    """Least reference slack of a linear price and matched-data witness."""

    def other(c):
        return softmax(np.log(d) + records @ c)

    def gap(c):
        return (other(c) - p) @ records

    solution = root(gap, np.zeros(records.shape[1]), tol=1e-11)
    c = solution.x
    q = other(c)
    assert np.linalg.norm(gap(c)) < 1e-10
    surplus = deficit(p, d, records @ c)
    direct = sig.oc.nc.entropy(q, d) - sig.oc.nc.entropy(p, d)
    assert abs(surplus - direct) < 1e-10
    return surplus, q


def models():
    bank, d = sig.lines()
    data, _ = sig.sr.inputs()
    p = sig.weights(data["reference"])
    x = np.array(
        [[(1 - np.trace(r[s]).real) / 2 for s in sig.oc.m.SWAPS[:2]] for r in bank]
    )
    return (
        p,
        d,
        {
            "mean": x.sum(axis=1, keepdims=True),
            "pair": x,
            "reset": sig.matrix(False, sig.RESET)[:, 1:],
            "phase": sig.matrix(True, sig.STOPS)[:, 1:],
        },
    )


def read():
    earlier = json.loads(sig.oc.OUT.read_bytes())
    weak = earlier["readings"]["weak"]["gain_interval"][0] / earlier["entropy_unit"]
    target = float(sig.oc.F(earlier["conditional_gap"]))
    allowance = weak - target
    p, d, comparisons = models()
    K = -np.log(p / d)
    scores = {}
    for name, matrix in comparisons.items():
        slack, rival = optimize(p, d, matrix)
        scores[name] = dict(
            min_slack=sig.packed(slack), matched_weights=sig.packed(rival)
        )

    def test(gain):
        return deficit(p, d, -gain * K) - allowance

    lo, hi = brentq(test, 0, 1), brentq(test, 1, 2)
    assert 0 < lo < 1 < hi
    return dict(
        chart=earlier["chart"],
        scale=sig.SCALE,
        inputs=scores,
        allowance=sig.packed(allowance),
        gain_range=sig.packed([lo, hi]),
        response_span_sufficient=sig.packed(np.sqrt(8 * allowance)),
        measured_physical_reserve=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
