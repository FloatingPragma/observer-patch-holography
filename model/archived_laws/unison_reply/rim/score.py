"""Single-instrument readings with the assignment labels covered."""

import json

import numpy as np
from scipy.stats import binomtest

from .. import packet, readout, forecast as chart
from . import forecast, fresh


def vector(arm, target):
    i, _, _ = arm
    v = target["home"]
    k = target["write"]
    row = readout.project(arm, v, k)
    # Duplicated home readings have one slot per incident physical edge.
    edges = {e: p for p, e in chart.edges(i).items() if v in p}
    close = row["meters"]["close"][-1]
    gain_free = []
    for e in sorted(edges):
        a, b = edges[e]
        slot = row["orders"][-1].index(b if a == v else a)
        gain = row["own_after"][-1][slot] - row["own_before"][-1][slot]
        gain_free.append(close[list(edges).index(e)] - gain * (1 if a == v else -1))
    return np.r_[gain_free, np.array(row["rate"][-1]).ravel()]


def log_ratio(x, a, b):
    """Log likelihood of b divided by likelihood of a. Covariance 3I."""
    return float((x - (a + b) / 2) @ (b - a) / 3)


def report():
    predicted = json.loads(forecast.BOOK.read_text())["cases"]
    cases = {}
    for name, arms in fresh.load():
        row = predicted[name]
        a, b = [np.asarray(row[key]) for key in ("a", "b")]
        scores = [log_ratio(vector(arm, row), a, b) for arm in arms]
        if min(abs(x) for x in scores) == 0 or scores[0] == scores[1]:
            raise ValueError("unresolved tie")
        cases[name] = dict(
            write=row["write"],
            site=row["home"],
            log_ratios=scores,
            single=int(scores[0] < 0) + int(scores[1] > 0),
            paired=int(scores[0] < scores[1]),
        )
    out = dict(receipt=packet.digest(fresh.BOOK), cases=cases)
    for field, n in (("single", 2), ("paired", 1)):
        total = sum(r[field] for r in cases.values())
        out[field] = dict(
            correct=total,
            trials=n * len(cases),
            expected=n * sum(r[field] for r in predicted.values()),
            chance_upper_tail=float(
                binomtest(total, n * len(cases), 0.5, alternative="greater").pvalue
            ),
        )
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
