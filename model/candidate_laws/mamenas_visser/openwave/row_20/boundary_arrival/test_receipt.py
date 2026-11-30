"""Read the raw first-arrival and work banks without using their producer."""
from hashlib import sha256
import json
from pathlib import Path

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_20.ranged_field.__main__ import (
    model_compatibility,
)

HERE = Path(__file__).parent


def work(banks, counts_key="draws"):
    value = 0
    for label, bank in banks.items():
        polarity, incoming = map(int,label.split("/"))
        counts = bank[counts_key]
        mean = sum(x*n for x,n in zip(bank["E"],counts,strict=True))/sum(counts)
        value += mean * polarity * (1 if incoming > 0 else -1)/16
    return value


def test_boundary_contrast_predicts_archived_and_fresh_work():
    data = json.loads((HERE/"records.json").read_bytes())
    prior = (HERE.parent/"single_source_axes/records.json").read_bytes()
    assert sha256(prior).hexdigest() == data["original_sha256"]
    for s, old in zip(data["stations"],json.loads(prior)["stations"],strict=True):
        g = {}
        for port, runs in s["cohorts"].items():
            wins = []
            for row in (runs["early"],runs["late"]):
                counts = row["blocks"]
                assert sum(a+b for a,b in counts) == data["shots"]
                wins.append(sum(a for a,_ in counts))
            g[port] = (wins[0]-wins[1])/data["shots"]
        near_shape = 1-2/old["range_records"]["156"][1][0]
        predicted = old["gain"][0]*near_shape*(g["50"]-g["25"])/g["1"]
        assert predicted == pytest.approx(s["original_gain_prediction"][0])
        escape = sum(b for _,b in s["escape"]["blocks"])/data["shots"]
        assert old["source_charge"]["in_unit"][0]*(g["50"]-g["25"])/(16*escape) == pytest.approx(s["preexisting_source_prediction"][0])
        reads = {}
        for port, data_row in s["work"].items():
            forward,reverse = map(work,data_row["banks"])
            reads[port] = 4096/16*(forward-reverse)/old["positive_unit"]["raw"]["work_odd"][0]
        fresh = reads["50"]-reads["25"]
        old_values = {r["port"]:r["work"]["reading"][0] for r in old["held"]}
        for name in ("preexisting_source_prediction","original_gain_prediction"):
            _,lo,hi = s[name]
            assert 0 < lo <= fresh <= hi
            assert lo <= old_values[50]-old_values[25] <= hi
        assert fresh == pytest.approx(s["work_difference"][0])
        reversed_difference = -predicted
        assert reversed_difference < 0 < s["work_difference"][1]



def test_larger_board_uses_common_held_work_banks():
    data = json.loads((HERE / "transfer.json").read_bytes())
    prior = (HERE.parent / "single_source_axes/records.json").read_bytes()
    assert sha256(prior).hexdigest() == data["original_sha256"]
    anchor = str(data["anchor"])
    for station, calibration in zip(data["stations"], json.loads(prior)["stations"], strict=True):
        rows = station["held_bands"]
        assert sum(row["owners"] for row in rows.values()) == 318
        for key in ("source_echo", "reference_echo"):
            for (ray0, ray1), roundtrip in zip(station[key]["true_key_by_reply"],
                                                station[key]["roundtrip_epochs"], strict=True):
                assert ray0[1] + ray1[0] == 0
                assert ray0[0] + ray1[1] > 0
                assert sum(ray0) + sum(ray1) == 32
                assert roundtrip % 2 == 0
        unit = calibration["positive_unit"]["raw"]["work_odd"][0]
        source_charge = calibration["source_charge"]["in_unit"][0]
        scores = dict.fromkeys(rows[anchor]["forecast"], 0)
        for band, row in rows.items():
            for bank in row["work"]["energy"]:
                assert all(sum(cell["counts"]) == data["work_shots"] for cell in bank.values())
            forward, reverse = [work(bank, "counts") for bank in row["work"]["energy"]]
            scale = data["age"] / (2 * data["matchings"])
            assert row["work"]["reading"][0] == pytest.approx(scale * (forward - reverse)/unit)
            early, late = row["race_source_first"]
            escape = station["source_escape"]
            assert row["forecast"]["first_arrival"]["interval"][0] == pytest.approx(
                source_charge * (early - late) / (2 * data["matchings"] * escape))
            for name, shape in row["templates"].items():
                expected = rows[anchor]["work"]["reading"][0] * shape / rows[anchor]["templates"][name]
                assert row["forecast"][name]["interval"][0] == pytest.approx(expected)
            if band != anchor:
                for name, forecast in row["forecast"].items():
                    lo, hi = forecast["interval"][1:]
                    observed_lo, observed_hi = row["work"]["reading"][1:]
                    overlaps = max(lo, observed_lo) <= min(hi, observed_hi)
                    assert overlaps == forecast["overlap"]
                    scores[name] += overlaps
        assert work(station["work_cut"], "counts") == 0
        assert scores == {"first_arrival": 11, "ambient_chord": 1,
                          "sphere_log": 7, "relay_inverse": 1}
        observed = {k: row["work"]["reading"][1:] for k, row in rows.items()}
        for name in rows[anchor]["templates"]:
            xs = {k: row["templates"][name] for k, row in rows.items()}
            assert not model_compatibility(list(rows), observed, xs)
