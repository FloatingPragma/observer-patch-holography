import json
from pathlib import Path


def test_energy_counts_refer_to_every_original_start():
    record = json.loads(Path(__file__).with_name("results.json").read_bytes())
    for lab in record["labs"]:
        for bank in lab["banks"]:
            assert sum(bank["counts"]) == record["shots_per_bank"]
            ground, first, second = bank["counts"][:3]
            assert ground == 0
            if bank["source"] == "hot":
                assert first > 0
                target = 1 if bank["stop"] == 0 else 1.5
                assert (second == 0) == (bank["stop"] == 0)
                assert abs(bank["mean_rungs"] - target) <= bank["radius_99_rungs"]
            else:
                assert bank["counts"][-1] == record["shots_per_bank"]

