"""Simultaneous conservative intervals from the two first-contact calibrations."""

import json
from math import log
from pathlib import Path
import sys

from scipy.stats import beta


def binomial(k, n, tail):
    if not 0 <= k <= n or not 0 < tail < 0.5:
        raise ValueError("Invalid binomial count or tail probability")
    return (
        0.0 if k == 0 else float(beta.ppf(tail, k, n - k + 1)),
        1.0 if k == n else float(beta.isf(tail, k + 1, n - k)),
    )


def projected(arms, alpha=0.05):
    # Four probabilities per law. Allow arbitrary dependence between
    # a ready answer and the subset paired with a ready reference.
    ratios = []
    for key in ("low", "high"):
        panel = arms[key]["receiver"]
        p = binomial(panel["ready"], panel["n"], alpha / 8)
        r = binomial(panel["both"], panel["reference"], alpha / 8)
        if min(*p, *r) <= 0:
            raise ValueError("Cannot bound the log ratio away from zero")
        ratios.append((p[0] / r[1], p[1] / r[0]))
    lo, hi = ratios
    return (32 * log(lo[0] / hi[1]), 32 * log(lo[1] / hi[0]))


if __name__ == "__main__":
    for law, arms in json.loads(Path(sys.argv[1]).read_bytes()).items():
        print(law, projected(arms))
