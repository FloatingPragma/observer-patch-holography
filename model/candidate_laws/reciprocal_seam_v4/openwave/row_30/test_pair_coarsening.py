"""Classify deterministic pooling of the ten-holder record and bound raw errors."""

from fractions import Fraction as Q
from itertools import product
import json
from math import factorial, log
from pathlib import Path


def partitions():
    # All maps of F,V,E to three labels. Discard empty labels and relabellings.
    for labels in product(range(3), repeat=3):
        if tuple(dict.fromkeys(labels)) == tuple(range(len(set(labels)))):
            yield tuple(
                "".join(k for k, b in zip("FVE", labels, strict=True) if b == j)
                for j in range(len(set(labels)))
            ) + ("O",)


def test_all_odd_retaining_partitions():
    raw = json.loads(Path(__file__).with_name("pair_entropy.json").read_bytes())
    assert raw["report"] == ["failure", "vacant", "even", "odd"]
    assert raw["step"] == 0.09 and sum(raw["weights"]) == 84
    hit = (71, 51)
    odd = (-5, -15)
    assert hit[1] * odd[0] - hit[0] * odd[1] == 810
    ref = dict(zip("FVEO", (10, 24, 3, 3), strict=True))
    ratios = {}
    for groups in partitions():
        q = {i: sum(ref[j] for j in block) for block in groups for i in block}
        ratios[groups] = (Q(q["V"], q["E"]), Q(q["E"], q["O"]))
        for k, panel in enumerate(raw["panels"][:2]):
            # Apply pooling to the raw per-link data before taking the slope.
            slope = 0.0
            for w, p, r, base in zip(
                raw["weights"],
                panel["positive"],
                panel["negative"],
                raw["reference"],
                strict=True,
            ):
                if not w:
                    continue
                for block in groups:
                    ix = ["FVEO".index(i) for i in block]
                    b = sum(base[i] for i in ix)
                    dp = sum(p[i] - r[i] for i in ix) / (2 * raw["step"])
                    slope -= w / 84 * log(b) * dp
            a, b = ratios[groups]
            predicted = (log(a) * hit[k] + log(b) * odd[k]) / 4200
            assert abs(predicted - slope) < 1e-12
    assert ratios == {
        ("F", "V", "E", "O"): (8, 1),
        ("FV", "E", "O"): (Q(34, 3), 1),
        ("FE", "V", "O"): (Q(24, 13), Q(13, 3)),
        ("F", "VE", "O"): (1, 9),
        ("FVE", "O"): (1, Q(37, 3)),
    }


def test_raw_probability_tolerance():
    # Positive exponential series for the upper bounds. For x>1 use
    # log x = 2 atanh((x-1)/(x+1)) > 2(x-1)/(x+1) for the lower bound.
    def upper(x, y):
        assert sum(y**j / factorial(j) for j in range(11)) > x
        return y

    limit = upper(Q(37, 3), Q("2.52"))
    eps = Q("1e-5")
    d = eps / Q(".09") + Q("1e-12")
    log_error = (2 + 4 * d) * eps / (Q(".075") - eps)
    h = 3 * limit * d + log_error
    assert h < Q(".001107")
    assert (142 * limit * d + 20 * h) / 4200 + 2 * h * d < Q(".000015")
    assert Q(22, 37) * Q(810, 4200**2) > Q(".000027")

    full = upper(8, Q("2.08"))
    h = (full + upper(Q(10, 3), Q("1.204"))) * d + log_error
    assert h < Q(".000632")
    assert (122 * full * d + 20 * h) / 4200 + 2 * h * d < Q(".00000987")
