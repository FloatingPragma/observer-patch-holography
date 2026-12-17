"""Portable receipt checks plus optional replay of the mounted full-size releases."""

import json
import os
from fractions import Fraction
from math import comb, floor, isqrt
from pathlib import Path

import pytest

from . import masked, order


def receipt(name="certificate"):
    return json.loads((order.HERE / f"{name}.json").read_text())


def test_exact_thresholds_and_reverse_count():
    saved = receipt()
    assert order.compare(saved["source_readings"]) == {
        k: v for k, v in saved.items() if k != "spheres"
    }
    fit = saved["fit"]
    s = saved["stops"]
    assert fit["events"] == 86527 and fit["comparable"] + fit["incomparable"] == comb(
        fit["events"], 2
    )
    # Independent counts, from each launch, with integer square roots.
    n = sum(t * (t + 1) // 2 for t in s)
    assert len(fit["thresholds_and_squared_ranges"]) == 28
    for i, j, t, dsq in fit["thresholds_and_squared_ranges"]:
        assert 1 + isqrt(floor(Fraction(dsq))) == t
        if j == 7:
            n += s[i] + 1 - t - fit["extra_time"]
        else:
            for x, y in [(i, j), (j, i)]:
                limit = min(s[x], s[y] - t)
                n += (limit + 1) * (s[y] - t + 1) - limit * (limit + 1) // 2
    assert n == fit["comparable"] == 2910676142
    assert fit["incomparable"] == 832741459
    assert Fraction(fit["max_gap_loss"]) < Fraction(fit["margin"])
    assert Fraction(saved["other_two_homes"]["strict_upper"]) < 1
    assert len(saved["control_extra_relation"]) == 1


def test_perturbation_and_strict_cone_boundary():
    saved = receipt()
    _, d, _ = order.stream.inputs()
    args = saved["stops"], d.tolist(), saved["source_readings"][0]["versions"]
    wrong = order.MILLI.copy()
    wrong[1] = (1000, 0, 0)
    with pytest.raises(ValueError, match="threshold at 0,1"):
        order.fit(*args, points=wrong)


def test_seven_external_reports_and_three_other_homes():
    archive = receipt()
    rec = receipt("masked")
    inputs = rec["inputs"]
    assert rec["check"] == masked.check(inputs, archive)
    shell = inputs["external_first_shell"]
    assert len(shell) == 7 and inputs["shared_rows"] == 152773440
    assert masked.infer(shell[::-1], archive["stops"]) == rec["check"]["receiver"]
    assert rec["check"]["receiver"]["forced"] == [
        [0, 1],
        [0, 2],
        [0, 3],
        [4, 5],
        [4, 6],
    ]
    assert rec["check"]["receiver"]["underestimate_pairs"] == 6
    assert rec["check"]["unfiltered_errors"] == [[0] * 7, [0] * 7, [0] * 4 + [-2] * 3]
    # Removing the only witness for one first contact breaks the certificate.
    with pytest.raises(ValueError, match="undetermined"):
        masked.infer([r for r in shell if r["key"] != 1597151117], archive["stops"])


def test_crossings_and_sharp_star():
    saved = receipt()
    assert sum(r["centres"] for r in saved["spheres"]) == 4660
    assert len(saved["neighbour_crossings"]) == 6
    # At time ±1 use opposite endpoints along each of three distinct rays.
    # Rotate the future labels, giving exactly three null cross links.
    rays = [(1, 0), (0, 1), (-1, 0)]
    for scale, expected in [(1, 3), (Fraction(1, 2), 0)]:
        lengths = [
            sum(
                (scale * (a + b)) ** 2
                for a, b in zip(rays[i], rays[(j + 1) % 3], strict=True)
            )
            for i, j in order.permutations(range(3), 2)
        ]
        assert max(lengths) <= 4 and lengths.count(4) == expected


@pytest.mark.skipif("OPH_V5_OBSERVATIONS" not in os.environ, reason="optional archive")
def test_full_replay():
    archive = receipt()
    obs = Path(os.environ["OPH_V5_OBSERVATIONS"])
    stage = Path(os.environ["OPH_STAGED_202"])
    assert [order.stars(obs, k) for k in range(1, 5)] == archive["spheres"]
    assert order.extract(stage) == archive["source_readings"]
    data = masked.np.memmap(stage / "v5-matched.bin", mode="r", dtype=order.stream.ROW)
    assert (
        masked.extract(data, obs / order.stream.SLICE / "material")
        == receipt("masked")["inputs"]
    )


def test_mirror_probe_in_both_fits():
    """Field test design only. No such probe is in the first-load archive."""
    chart = receipt()["fit"]
    centres = chart["positions_milli"]
    loss = Fraction(chart["max_gap_loss"])
    for sign in (1, -1):
        # Positive z is A1 (index 2), negative is A2 (index 3).
        near, far = (2, 3) if sign == 1 else (3, 2)
        probe = (0, 0, 1600 * sign)
        for i, count, inside in [
            (0, 1, True),
            (near, 1, True),
            (far, 1, False),
            (far, 2, True),
        ]:
            d2 = Fraction(
                sum((a - b) ** 2 for a, b in zip(centres[i], probe, strict=True)), 10**6
            )
            radius = count - chart["cut"]
            if inside:
                assert d2 < (radius - loss - Fraction(1, 10)) ** 2
            else:
                assert d2 > (radius + Fraction(1, 10)) ** 2
