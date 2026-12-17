import json
from fractions import Fraction as F
from itertools import permutations

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyframe import (
    delay as d,
)


def test_priority_and_moments():
    for k in (0, 1, 2, 3):
        ranks = list(permutations(range(2 * k + 1)))
        count = sum(r[0] == 2 * k for r in ranks)
        assert F(count, len(ranks)) == F(1, 2 * k + 1)
    for p in (13 / 128, 1 / 4, 117 / 128):
        for gate in ("fixed", "redraw", "absorbing"):
            tail = [
                p ** (2 * j + 1)
                * (
                    1 / (2 * j + 1)
                    if gate == "fixed"
                    else (1 / 3) ** j
                    if gate == "redraw"
                    else int(j == 0)
                )
                for j in range(240)
            ]
            assert abs(1 + 2 * sum(tail) - d.prediction(p, gate)[0]) < 1e-12
            if gate == "fixed":
                assert (
                    abs(
                        sum((2 * j + 1) * t for j, t in enumerate(tail))
                        - p / (1 - p * p)
                    )
                    < 1e-12
                )


def test_checkpoints():
    x = d.run()
    ref = json.loads((d.f.HERE / "delay.json").read_text())
    assert x["flat_slope_floor"] > 3
    assert x["flat_slope_ceiling"] < 2.7
    for row, old in zip(x["records"], ref["records"], strict=True):
        for k in ("ticks", "extra_ticks", "replies", "passed"):
            assert row[k] == old[k]
        assert row["ticks"] == row["extra_ticks"] + row["ticks_through_first_pair"]
        assert row["replies"] == row["additional_replies"] + row["coupled_flat_replies"]
        assert row["coupled_flat_replies"] == d.N + 2 * row["survival_orders"][0]
    _, _, _, high, redraw, flat = x["records"]
    assert abs(high["static_forecast"] - high["mean_interval"]) < 0.01
    assert abs(high["flat_forecast"] - flat["mean_interval"]) < 0.05
    assert high["extra_ticks"] > redraw["extra_ticks"] > flat["extra_ticks"] == 0
