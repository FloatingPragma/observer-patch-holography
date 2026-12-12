"""Independent checks of the late pulse, control and group convention."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.optics.field import (
    UNIT,
    transfer,
    current,
)

FILE = Path(__file__).with_name("measurements.json")


def test_first_excess():
    run = json.loads(FILE.read_text())
    cone, regular = run["stations"]
    assert (cone["source"], cone["receiver"]) == (9, 429)
    assert (regular["source"], regular["receiver"]) == (16, 31)
    late = run["late"]
    assert late["other_way"] == [4, 13, 0, 0, 0, 0]
    assert late["through_centres"] == [18, 18, 0, 0, 0, 0]
    for i in (5, 6, 7):
        assert cone["sample"][str(i)][0] == regular["sample"][str(i)][0]
    for s in (cone, regular):
        assert abs(s["sample"]["6"][0] - Q(3 * UNIT, 9**6)) <= Q(1, 2)
    main = cone["sample"]["8"][0]
    ref = regular["sample"]["8"][0]
    mutant = run["gains"]["altered_eighth"]
    assert abs(main - mutant - Q(108 * UNIT, 5 * 9**8)) <= 1
    assert abs(mutant - ref - Q(51 * UNIT, 9**8)) <= 1
    assert -12.12 < late["observed_opening"] < -12.11
    sides = run["gains"]["altered_sides"]
    shifted = [a - b for a, b in zip(cone["side_samples"][7], sides, strict=True)]
    assert all(abs(x - Q(18 * UNIT, 5 * 9**7)) <= 1 for x in shifted[:2])
    assert shifted[2:] == [0] * 4


def test_calibration():
    versions = json.loads(FILE.read_text())["gains"]
    for rule in ("native", "unit"):
        g = versions[rule]
        assert g["faces"] == 2562 and g["unresolved_at_64"] > 0
        assert g["worst_normalized_ppb"] <= 17
        assert len(g["rejected_other_rule"]) == 12
        for v in g["examples"] + [g["weakest"]]:
            a, b, m = (v[k] for k in ("numerator", "denominator", "degree"))
            lo, hi = Q(a - 18, b + m), Q(a + 18, b - m)
            assert lo <= (Q(6, m) if rule == "native" else Q(1)) <= hi
            if m == 5:
                assert lo > 1 if rule == "native" else hi < Q(6, 5)


def test_direction_and_delay_of_known_plane_front():
    # Unit marked signal at 5, earlier neighbor 4 on rim side 0.
    marks = np.zeros((9, 7), dtype=np.int64)
    for k in range(7):
        t = 4 if k == 1 else 5
        marks[t : t + 2, k] = [UNIT, -UNIT]
    z = np.exp(-1 / 12 - 2j * np.pi / 16)
    out = current(transfer(marks, z), 30)
    np.testing.assert_allclose(
        [out["delay"], out["bearing"]], [5, 30], rtol=0, atol=1e-12
    )


def test_same_signal_opposite_shifts():
    data = json.loads(FILE.read_text())
    intervals = {
        (v["decay"], v["period"]): v["hand_radians"] for v in data["differences"]
    }
    assert intervals[12, 16][0] > 0 and intervals[12, 8][1] < 0
    assert intervals[12, 24][0] > 0 and intervals[24, 24][1] < 0
    co, fl = data["stations"]
    for a, b in zip(co["readings"], fl["readings"], strict=True):
        for entry in (a, b):
            assert entry["added_wait"] == 2
            assert abs(entry["reverse_delay"] - entry["full"]["delay"]) < 1e-6
        for k in ("bearing", "delay", "amplitude"):
            assert abs(a["without_returns"][k] - b["without_returns"][k]) < 1e-5
