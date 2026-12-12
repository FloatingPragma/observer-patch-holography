"""Read raw marks, angular transport, calibration and clock outcomes."""

from fractions import Fraction as Q
import json
from math import comb

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.atlas import (
    first,
    separation,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.detector import (
    hands,
    MAX_BANKS,
    match,
    UNIT,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.measure import (
    HERE,
    Survey,
)

DATA = json.loads((HERE / "measurements.json").read_text())


def test_two_independent_ratios():
    for row, fan in zip(DATA["charts"], (5, 6), strict=True):
        poly = row["polygon"]
        assert len(poly["turns"]) == fan and len(poly["radii"]) == fan
        assert all(r["step"] == 1 for r in poly["turns"])
        zz = row["radial"]
        lo, hi = map(Q, zz["counter_bounds"])
        assert lo <= Q(6, fan) <= hi
        assert hi - lo < 2e-10
        for r in poly["chords"] + poly["radii"]:
            assert r["front"]["at"] == 4
            assert r["hand"]["radians"][0] < 10 < r["hand"]["radians"][1]


def test_first_contact_from_archive():
    s = Survey(4)
    for arm in DATA["charts"]:
        for z in arm["trials"]:
            ref = first(s, arm["centre"], z["source"], z["receiver"])
            assert ref == z["forecast"]
            stamps = z["observed"]
            for j in (0, 1):
                match(ref, stamps[j], j)
                assert (
                    abs(stamps[j]["delta"] / UNIT - float(Q(ref["magnetic"])))
                    <= 1 / UNIT
                )
            assert (
                separation(stamps[0]["sides"], z["central_mark"]["sides"])
                == z["opening_degrees"]
            )
            for hand in (z["home"], z["other"]):
                counts = dict(moved_and_quarter_turned=hand["banks"])
                pair = hands.elapsed(counts, MAX_BANKS)
                assert hands.outward(pair) == hand["radians"]
                assert pair[0] < 2 + 2 * ref["first"] < pair[1]


def test_two_sides_and_matching_choice():
    cone, flat = [p["trials"] for p in DATA["charts"]]
    for i, r in ((1, 2), (5, 4)):
        z = cone[i]["forecast"]
        n = comb(2 * r - 1, r // 2 - 1)
        assert sorted(x for x in z["paths"] if x)[:2] == [n, n]
        assert sum(z["paths"]) - sum(z["bypassing_centre"]) == comb(r, r // 2)
        assert (
            sorted(x for x in flat[i]["forecast"]["paths"] if x)
            == [comb(2 * r - 1, r)] * 2
        )
    assert DATA["parked"]["first"] == 8
    assert [row["forecast"]["first"] for row in cone[3:]] == [6, 7, 8, 7, 6]
    assert [row["forecast"]["first"] for row in flat[3:]] == [8] * 5
    short = DATA["shorter_arc_control"]
    assert short["opening_degrees"] == cone[-1]["opening_degrees"] == 30
    assert short["forecast"]["first"] == cone[-1]["forecast"]["first"] == 6
