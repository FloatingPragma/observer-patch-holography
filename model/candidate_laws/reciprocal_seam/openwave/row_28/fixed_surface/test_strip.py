"""Static controls and calibration sensitivity."""

from fractions import Fraction as Q
import json

from model.candidate_laws.reciprocal_seam.openwave.row_28.fixed_surface import read


def test_replay():
    rec = json.loads((read.HERE / "record.json").read_text())
    assert read.record() == rec
    assert {p["reciprocal"] for p in rec["partners"] if p["disjoint"]} == {
        "1/9",
        "-1/9",
        "2/15",
    }
    lo, hi = map(Q, rec["minimum_optical_radius_bracket"])
    assert 139044 * 10**15 < lo < hi < 139046 * 10**15


def test_horizon_controls():
    a, b = read.controls()
    assert (
        a["gravity_squared_times_area_over_4pi"]
        == b["gravity_squared_times_area_over_4pi"]
        == "1"
    )
    assert a["squared_ratio"] == "1" and b["squared_ratio"] == "9"


def test_density_scope():
    count = 20 * 4**202
    # A much smaller fraction could be assigned to a small neighbourhood.
    assert read.bracket(count, Q(1, count**2), read.PIXEL)[1] < 1
    # For one central owner the lower bound still exceeds 10^20.
    assert read.bracket(count, Q(1, count), read.PIXEL)[0] > 10**20
