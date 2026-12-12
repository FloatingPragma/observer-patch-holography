"""Cross-check the disk transfer in acceleration units and attain each bound."""

import json
from math import isclose, sqrt

from model.candidate_laws.reciprocal_seam.openwave.experiments.enclosing_survey.resolved import (
    compare,
)


def test_predictions():
    source = json.loads(compare.RINGS.read_text())["panels"]
    prices = json.loads(compare.PRICES.read_text())["comparisons"]
    report = compare.result()
    assert set(source) == {"figure7", "figure8"}
    for figure, panel in report["reductions"].items():
        assert len(panel["rings"]) == 5
        for row, src in zip(panel["rings"], source[figure]["rings"], strict=True):
            r = src["radius_kpc"] * 3.085677581491367e19
            g = (1000 * src["baryonic_kms"]) ** 2 / r
            assert row["ordinary_widths"] < 0
            for model, a in (
                ("mask_paired", prices["mask"]["paired"]["orbit_scale"]),
                ("stock_cold", prices["inputs"]["cold"]["orbit_scale"]),
            ):
                actual = (1000 * row[model]["speed_kms"]) ** 2 / r
                assert isclose(actual, g + sqrt(a * g), rel_tol=3e-9)
                assert row[model]["widths"] > 5.53


def test_sharp_upper_and_lower_boxes():
    report = compare.result()
    for panel in report["reductions"].values():
        assert [b["compatible"] for b in panel["bounds"]] == [False, True]
        for j, box in enumerate(panel["bounds"]):
            for model, scales in report["models"].items():
                factor = scales["orbit_factor"]
                fraction = box["upper_profile_fractions"][model]
                scores = []
                for row in panel["rings"]:
                    b = row["ordinary_kms"]
                    f = row[model]["equivalent_deficit"]
                    v = sqrt(b * b + 1.5 * factor * 299792.458**2 * f * fraction)
                    upper = row["observed_kms"] + (j + 1) * row["width_kms"]
                    assert isclose(
                        row[model]["upper_deficits"][j],
                        (upper**2 - b * b) / (1.5 * factor * 299792.458**2),
                        rel_tol=1e-8,
                    )
                    scores.append((v - row["observed_kms"]) / row["width_kms"])
                assert isclose(max(scores), j + 1, abs_tol=1e-7)
                assert scores.index(max(scores)) == 4
                assert (min(scores) >= -(j + 1)) == box["compatible"]
                assert fraction < 0.125
