"""Exact integer propagation and finite settlement-level errors."""
from math import exp, log, sqrt
from pathlib import Path
import json

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .detector import opposite

D, G = 1/sqrt(5), 3/5


def forecasts(n, reverse):
    """Trace over isotropic openings. Matrices send source columns to output rows."""
    m = 3*n
    edge = opposite(contacts(n))
    k = np.kron(np.eye(n, dtype=np.int64), np.full((3, 3), 2, dtype=np.int64))
    eye = np.eye(m, dtype=np.int64)
    ideal = (k-3*eye)[edge]
    actual = (k-(3 if reverse else 1)*eye)[edge]
    left = right = eye
    expected = []
    for t in range(5):
        expected.append(D*int((left*right).sum())/(m*15**t))
        left, right = ideal@left, actual@right
    sign = -1 if reverse else 1
    return expected + [sign*D/5, sign*D*2/25]


def radius(count, var, tail):
    a = 2*log(2/tail)/(3*count)
    return a+sqrt(a*a+2*var*log(2/tail)/count)


def readings(row, arm):
    """The seven planned scores, then the bias, joint score and two marks."""
    n, count = row["n"], row["count"]
    m = 3*n
    scales = [m*3**t for t in range(5)] + [m, m, m, n, 81*m, 81*m]
    means = [v/(count*k) for v, k in zip(arm["sums"], scales, strict=True)]
    windows = []
    for k in range(7):
        if row["literal"]:
            pairs = count//2
            total = arm["differences"][k]/(2*scales[k]**2)
            v = min(1., (total+2*log(5600))/(pairs*(1-exp(-1))))
            tail = .01/56
        else:
            v, tail = 1.8/m, .01/28
        windows.append(radius(count, v, tail))
    windows.append(radius(count, 1/m, .01/14))
    if arm["reverse"] and not row["literal"]:
        windows.append(radius(count, 1/n, .01/14))
        windows.extend([radius(count, 1.8/m+(D*G)**2/4, .01/14)]*2)
    return means[:len(windows)], windows


def extra(row, arm):
    bias = 1/30 if row["literal"] and arm["reverse"] else 0
    if row["literal"] or not arm["reverse"]:
        return [bias]
    marks = [sum(D*p*(1-p)**(j-1)*G**j for j in range(1, 5)) for p in (1/2, 2/5)]
    return [bias, D**3*3/5, *marks]


def results(rows):
    for row in rows:
        n = row["n"]
        for arm in row["arms"]:
            means, widths = readings(row, arm)
            forecasts_here = forecasts(n, arm["reverse"])
            rivals = forecasts(n, not arm["reverse"])
            checks = ["in" if abs(x-y) <= w else "miss"
                      for x, y, w in zip(means, forecasts_here+extra(row, arm), widths, strict=True)]
            tied = [i for i in range(7) if abs(means[i]-rivals[i]) <= widths[i]]
            print(n, "literal" if row["literal"] else "echo",
                  "reversal" if arm["reverse"] else "positive")
            print("  mean", " ".join(f"{x:.5f}" for x in means))
            print("  half", " ".join(f"{x:.5f}" for x in widths))
            print("  goal", " ".join(f"{x:.5f}" for x in forecasts_here+extra(row, arm)))
            print("  missed", [i for i, status in enumerate(checks) if status == "miss"],
                  "other forecast inside", tied)


if __name__ == "__main__":
    results(map(json.loads, Path(__file__).with_name("receipts.jsonl").read_text().splitlines()))
