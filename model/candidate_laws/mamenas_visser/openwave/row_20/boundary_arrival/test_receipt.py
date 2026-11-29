"""Read the raw first-arrival and work banks without using their producer."""
from hashlib import sha256
import json
from pathlib import Path

import pytest

HERE = Path(__file__).parent


def work(banks):
    value = 0
    for label, bank in banks.items():
        polarity, incoming = map(int,label.split("/"))
        mean = sum(x*n for x,n in zip(bank["E"],bank["draws"],strict=True))/sum(bank["draws"])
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
