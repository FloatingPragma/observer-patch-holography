"""A nested two-class comparison from ordinary three-colour counts."""

from fractions import Fraction as F
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")


def score(word):
    """Coefficients of ln2, ln3 in the colour term, for one to three sites."""
    doublet = [x for x in word if x != 2]
    k = len(doublet)
    same = len(set(doublet)) == 1
    return (int(k % 2) + 2 * int(k == 3 and same), F(3, 2) * int(k == 2 and same))


def mean(words, weights):
    total = sum(int(x) for x in weights)
    rows = [(score(w), int(y)) for w, y in zip(words, weights, strict=True)]
    return tuple(sum(F(y) * a[i] for a, y in rows) / total for i in (0, 1))


def uniform(size):
    return mean(product(range(3), repeat=size), [1] * 3**size)


def octet():
    """Integer columns for a product of three determinants, then GI even."""
    words = n.basis()[1]

    def det(sites):
        a, b, c = (words[:, n.LABELS.index(x)] for x in sites)
        return (b - a) * (c - a) * (c - b) // 2

    v = det("GHA") * det("IBC") * det("DEF")
    w = words.copy()
    w[:, [6, 8]] = words[:, [8, 6]]
    power = 3 ** np.arange(8, -1, -1)
    rows = np.searchsorted(words @ power, w @ power)
    y = v + v[rows]
    return words[:, 6:9], y, F(int(y @ y), int(4 * (v @ v)))


def margin(record):
    return [
        record["GH"][i] + record["HI"][i] - record["H"][i] - record["GHI"][i]
        for i in (0, 1)
    ]


def report():
    prior = json.loads(n.OUT.read_bytes())
    assert prior["manifest_sha256"] == n.reg.DIGEST
    words, y, accept = octet()
    rates = {
        s: mean(words[:, ["GHI".index(c) for c in s]], y * y)
        for s in ("H", "GH", "HI", "GI", "GHI")
    }
    ref = {s: uniform(len(s)) for s in rates}
    i3 = [3 * ref["H"][i] - 3 * ref["GH"][i] + ref["GHI"][i] for i in (0, 1)]
    derivative = {}
    for region, item in prior["regions"].items():
        c = F(3, 10) * F(item["switch_slope"])
        derivative[region] = dict(
            log3_coefficient=c,
            per_dial=round(float(c) * log(3), 12),
            high_minus_low=round(float(c) * log(3) / 4, 12),
        )
    return dict(
        manifest_sha256=n.reg.DIGEST,
        coefficients=["ln2", "ln3"],
        uniform=ref,
        uniform_margin=margin(ref),
        uniform_I3=i3,
        symmetric_outer=dict(accept=accept, records=rates, margin=margin(rates)),
        colour_entropy_change=derivative,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
