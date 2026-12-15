"""Offline tests on the saved local frequency tables. No joint times are read."""

from fractions import Fraction as F
from hashlib import sha256
import json

import numpy as np
import pytest

from . import timing_radius as t

DATA = json.loads(t.OUT.read_bytes())
RAW = DATA["marginals"]


def test_receipt_and_labels():
    assert DATA == t.report(RAW)
    assert (
        sha256(json.dumps(RAW, separators=(",", ":")).encode()).hexdigest() == t.LOCAL
    )
    for k, end in enumerate("AE"):
        assert RAW[end]["clock"] == [2 + k + 3 * i for i in range(6)] + [None]
        assert all(sum(x) == t.DENOM for x in RAW[end]["pilots"])


@pytest.mark.parametrize("end", "AE")
def test_held_opportunities_and_independent_four_bin_inversion(end):
    arm = RAW[end]
    pilots = np.array(arm["pilots"]) / t.DENOM
    slots = [0, 1, 2, 4]
    design = pilots[1:, slots].T
    for setting in t.APERTURES:
        for stop in arm[setting]:
            for row in stop:
                assert min(row) >= 0 and abs(sum(row) - t.GRID) <= 25
                q = t.interval(row, arm["pilots"], end, F(0))[0]
                x = F(row[0], t.GRID) / (F(1, 4) if end == "A" else F(3, 8))
                assert 0 < q < 1 and 0 < x < 1
                for j in range(7):
                    b, lsum, h, d = t.coefficients(arm["pilots"], j)
                    assert abs(
                        b + lsum * x + (h + d * q) * x**2 - F(row[j], t.GRID)
                    ) < F(1, 10**13)
                # Recover all four nonblank weights without imposing equal arms.
                a, b, same, other = np.linalg.solve(
                    design, np.array(row)[slots] / t.GRID
                )
                assert abs(a - b) < 1e-11
                assert abs(same + other - float(x * x)) < 1e-11
                assert abs(1 - 2 * other / (same + other) - float(q)) < 1e-8


def test_certified_turns_and_limits():
    peaks = [[11, 19], [7, 19], [15], [11], [11, 19], [7], [11], [11, 19], [7, 15]]
    for end in "AE":
        for setting in t.APERTURES:
            nominal, robust = [
                t.analyse(RAW[end], end, setting, e) for e in (F(1, 10**12), t.EPS)
            ]
            if setting == "direct":
                assert nominal["adjacent"] == robust["adjacent"] == peaks
                assert robust["least_best_margin"] > 0.060
            else:
                assert sum(map(len, nominal["adjacent"])) == 17
                assert sum(map(len, robust["adjacent"])) == (15 if end == "A" else 13)
                assert all(19 in group for group in robust["adjacent"])
                assert robust["least_best_margin"] > 0.029
    loose = t.analyse(RAW["E"], "E", "filtered", F(1, 10**6))["any_outer"]
    assert [k for k, group in enumerate(loose) if not group] == [3, 8]


def test_fixed_path_and_geodesic_controls():
    # Keep both detector paths and occupation fixed. Vary just the private
    # mixture for a false radial peak. First-bin probabilities stay identical.
    for end in "AE":
        pilots = RAW[end]["pilots"]

        def reconstruct(q):
            x = F(1, 8)
            mix = [
                (1 - x) ** 2,
                x * (1 - x),
                x * (1 - x),
                x * x * (1 + q) / 2,
                x * x * (1 - q) / 2,
            ]
            row = [
                round(
                    t.GRID
                    * sum(p * y for p, y in zip(mix, column, strict=True))
                    / t.DENOM
                )
                for column in zip(*pilots, strict=True)
            ]
            return row[0], t.interval(row, pilots, end, t.EPS)

        for q in ((0.25, 0.75, 0.25), (9 / 64, 0, 9 / 64)):
            first, intervals = zip(*(reconstruct(F(x)) for x in q), strict=True)
            assert len(set(first)) == 1
            assert (intervals[1][0] > max(intervals[0][1], intervals[2][1])) == (
                q[1] > 0.5
            )
