"""Quantify the source-dependent part of a retained SWAP digit across the full overlap family."""

from fractions import Fraction as F
from itertools import product
import json
import math

import numpy as np
from scipy.special import xlogy

from workspace import HERE, result
from work import turn
from spectral_cap import EDGE, UNIT, dot_negative


def fair_score(r):
    return float((xlogy(1 + r, 1 + r) + xlogy(1 - r, 1 - r)) / 2)


def bands():
    bands = ((0, 1), (1, 2), (0, 2), (0, 1, 2))
    allrows = []
    for a, b in product(bands, repeat=2):
        # A line k survives one positive sharp comparison per higher local level of 2^-k
        # Gibbs suppression. For the full triplet use two lower and one middle comparison.
        pa = {k: F(2 ** (2 - k), sum(2 ** (2 - j) for j in a)) for k in a}
        pb = {k: F(2 ** (2 - k), sum(2 ** (2 - j) for j in b)) for k in b}
        p = sum(pa[i] * pb.get(i, 0) for i in a)
        matched = math.log(2) * float(p) - fair_score(float(p))
        allrows.append(
            dict(
                ordinary_A=a,
                ordinary_B=b,
                coincidence=str(p),
                relative_to_fair=float(p) * math.log(2),
                matched_rate_information=matched,
            )
        )
    return allrows


def run():
    rng = np.random.default_rng(190127035)
    op = turn(EDGE)
    n = 2**24
    stocks = []
    for r in (0, 1 / 16, 1 / 4, 1 / 2, 3 / 4, 15 / 16, 1):
        u = np.array([1.0, 0, 0])
        v = np.array([math.sqrt(r), math.sqrt(1 - r), 0])
        # Distinct histories really apply the native transformation at both ports.
        for w in range(16):
            a, b = u.copy(), v.copy()
            for step in range(4):
                if w & (1 << step):
                    a, b = op @ a, op @ b
                assert abs(dot_negative(a, b) - (1 - r) / 2) < 1e-15
        raw_cal = int(rng.binomial(n, dot_negative(u, v)))
        raw = int(rng.binomial(n, dot_negative(u, v)))
        # Freeze the log-score from the ordinary known preparation and check with held native digits.
        scores = [math.log1p(r), math.log1p(-r) if r < 1 else 0.0]
        formed = ((n - raw) * scores[0] + raw * scores[1]) / n
        wd = abs(scores[0] - scores[1]) * UNIT / math.sqrt(n) if r < 1 else 0
        assert abs(formed - fair_score(r)) < wd + 1e-13
        stocks.append(
            dict(
                r=r,
                ordinary_calibration_negative=raw_cal,
                held_negative=raw,
                reads=n,
                frozen_score=scores,
                held_excess=formed,
                exact=fair_score(r),
                simultaneous_99=[formed - wd, formed + wd],
            )
        )
    archive = json.loads((HERE / "primary.json").read_text())
    screens = []
    for row in archive["rows"]:
        equal, quiet, active = row["initial_frequency_counts"]
        n = sum((equal, quiet, active))
        # Exact native source geometry gives r=1 for matched binary sectors, 0 otherwise.
        # The independently observed initial mark rate is three quarters in the population.
        delta = equal * math.log(2) / n
        norm = (equal + quiet) / n * math.log(3 / 2) + active / n * math.log(1 / 2)
        witness = delta - norm
        assert abs(witness - row["observed_conditional_information_log_score"]) < 2e-12
        screens.append(
            dict(
                level=row["level"],
                seen=n,
                source_counts=[equal, quiet, active],
                fair_comparator_nats=delta,
                mark_only_nats=norm,
                source_information_nats=witness,
            )
        )
    return dict(
        seed=190127035,
        ordinary_overlaps=stocks,
        common_spectral_bands=bands(),
        disjoint_sectors=dict(relative_to_fair=0, matched_rate_information=0),
        archive=screens,
        archive_exact=dict(
            relative_to_fair=math.log(2) / 2, source_information=3 * math.log(4 / 3) / 4
        ),
    )


if __name__ == "__main__":
    result("row19_overlap/overlap-family", run())
