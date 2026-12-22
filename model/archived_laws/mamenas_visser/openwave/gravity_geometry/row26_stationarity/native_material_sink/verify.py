"""Decode the archived census and seeded spectral readings independently."""

import gzip
import json
from pathlib import Path


def main():
    receipt = Path(__file__).with_name("records.json.gz")
    data = json.loads(gzip.decompress(receipt.read_bytes()))
    for location in ("centre", "wide"):
        row = data[location]
        n = row["owners"] * row["sweeps"]
        assert row["independent_internal_bits"] == n * 30 * 8
        assert row["reproduced_detector_bits"] == n * 24
        assert row["local_before_and_after_rotor_reads"] == n * (60+3) * 2
        assert row["maximum_outer_weight_difference"] == 0
        assert 0 < row["local_turns_changing_population"] < n * (60 + 3)
        assert 2 * row["authenticated_reciprocal_gateway_words"] + row[
            "exterior_gateway_words_used_without_peer"
        ] == n * 3
    size = data["detector_trials_per_bank"]
    for station in data["independent_detectors"]:
        for site, panel in station["panels"].items():
            for epoch in ("before", "after"):
                for row in panel["spectra"][epoch]:
                    a, b, c = row["counts"]
                    low, high = row["mean_relative_rung"]
                    assert a+b+c == size
                    assert low <= (c-a)/size <= high
                    assert low <= 0 <= high
                    assert row["predicted"][0] == row["predicted"][2]
            if site == "centre":
                control = panel["spectra"]["planted_one_gap"]
                counts = control["counts_by_rung_and_remaining_supply"]
                assert sum(map(sum, counts)) == size
                assert sum(a for a, _ in counts) > 0
                assert control["mean_work_into_material"][0] > 0
    print("Verified the aggregate addressed rotor books and separate work control.")


if __name__ == "__main__":
    main()
