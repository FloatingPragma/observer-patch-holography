"""Identify silent rail transfers and an apparent curvature determined by the guide."""
import gzip
import json
import math


from model.candidate_laws.mamenas_visser.openwave.row_02.charged_flight.__main__ import (
    FAMILY, HERE, Q, STARTS, acquire, angle_read, signed_error,
)
from model.experiments.replay_comparison import check_replay


def test_all_joint_readings_and_independent_standing_gap():
    receipt = acquire()
    # Opposite rounding on another platform can move one synthetic event
    # between adjacent sign words; every other field replays exactly.
    check_replay(
        receipt,
        json.loads(gzip.decompress((HERE/"counts.json.gz").read_bytes())),
        count_allowance=lambda path: int("native_sign_word_counts" in path),
    )
    for station in receipt["stations"]:
        assert len({tuple(r["source"]) for r in station["sources"]}) == 18
        for row in station["sources"]:
            assert sum(row["native_sign_word_counts"].values()) == STARTS
            assert row["native_pilot"]["q"] is None
            assert row["native_pilot"]["visibility_upper"] < .00005
            lo, hi = row["coherent_ring_pilot"]["q"]
            assert lo <= Q <= hi
            for t, expected in enumerate((.8, .66)):
                bank = row["native_charge_address_lags"][t]
                assert abs(bank["draws"][0]/STARTS - expected) < signed_error(STARTS, FAMILY)/2
                assert row["literal_launch_lags_1_2"][t] == {
                    "R_original_refused": STARTS, "L_original_refused": STARTS}
            gap = sorted(abs(x) for x in angle_read(row["energy_gap_banks"], FAMILY))
            for turns, name in enumerate(("one_turn", "two_turns"), 1):
                result = row[name]
                for bank in result["lags"]:
                    assert len(bank) == 2
                    assert all(sum(r["R_L"])+r["refused"] == STARTS for r in bank)
                lo, hi = result["curvature_in_step_units"]
                # Independently measured internal phase predicts the accepted guide curvature.
                assert lo <= math.tan(turns*gap[1]) and hi >= math.tan(turns*gap[0])
            assert row["one_turn"]["curvature_in_step_units"][1] < row["two_turns"]["curvature_in_step_units"][0]
