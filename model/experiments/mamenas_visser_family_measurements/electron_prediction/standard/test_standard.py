import json

import numpy as np

from . import __main__ as s


def receipt():
    return json.loads((s.HERE / "results.json").read_bytes())


def test_rest_input_allows_no_calibrated_readout():
    names = ("source_sha256", "level", "cell", "ports", "bookings", "clock_bits")
    pure = {k: k for k in names}
    assert s.raw_rest_inputs({**pure, "anchor": object(), "arbitrary_calibrated_output": object()}) == pure


def test_two_station_clocks_and_edges_are_replayed():
    data = receipt()
    assert data["actual_banks"] == 2408 < data["bank_limit"]
    for mesh, arms in data["bridge"].items():
        n = int(mesh[4:])
        for name, a in arms.items():
            rate = {"common": 1, "double_rate": 2, "double_break": 1, "literal": n, "unbroken": 1}[name]
            for band in a["relative_rate_by_winding"].values():
                assert band[1] < rate < band[2]
            for lab in a["labs"]:
                ops = list(lab["opportunities"].values())
                assert ops == sorted(set(ops))
                for read in lab["channels"].values():
                    assert read["held_agrees"] and str(read["held_tick"]) not in read["train"]
                    assert len(read["train"]) >= 2
            assert all(a["labs"][0]["channels"][k]["train"] != a["labs"][1]["channels"][k]["train"]
                       for k in a["labs"][0]["channels"])


def test_null_timing_gate_matches_a_spatially_translated_pulse():
    n, winding, ticks = 64, 2, 10
    size = s.rest.LENGTH * n
    q = 2 * np.pi * winding / size
    wave = np.exp(1j * q * np.arange(size))[:, None] * np.ones((1, 2)) / np.sqrt(2 * size)
    received = s.rest.guide.trace_flight(wave.copy(), np.eye(2), ticks, True)
    assert abs(np.conj(np.vdot(wave, received)) - s.rest_null(n, winding)(ticks)) < 1e-12


def test_common_signed_beats_blank_and_independent_scale():
    d = receipt()
    arms = d["bridge"]["mesh64"]
    a = arms["common"]
    assert a["scale_GeV_per_rest_chart_frequency"][1] > 194
    assert a["scale_GeV_per_rest_chart_frequency"][2] < 195
    assert a["scale_PDG_one_sigma"] == a["scale_GeV_per_rest_chart_frequency"][0]*d["Z_one_sigma_GeV"]/d["Z_GeV"]
    assert set(a["ports"]) == {"1", "2", "4", "10"}
    for key, row in a["ports"].items():
        assert s.intersects(row["beat"], row["beat_from_separate_arms"])
        assert row["energy_GeV"][0] == row["ratio_to_Z"][0] * d["Z_GeV"]
        assert a["neutral_null"][1] < 0 < a["neutral_null"][2]
        assert row["beat"][1] * row["beat"][2] > 0
        assert s.intersects(row["energy_GeV"], s.product(arms["double_rate"]["ports"][key]["energy_GeV"], 2))
        assert s.intersects(row["energy_GeV"], s.product(arms["double_break"]["ports"][key]["energy_GeV"], 2))
        assert s.intersects(row["energy_GeV"], s.product(arms["literal"]["ports"][key]["energy_GeV"], 64))
    assert arms["unbroken"]["scale_GeV_per_rest_chart_frequency"] is None
    assert arms["unbroken"]["Z_frequency"][1] < 0 < arms["unbroken"]["Z_frequency"][2]
