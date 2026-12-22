"""Decode the sealed refresh balances independently of the producer."""

import gzip
import json
from pathlib import Path


def main():
    f = Path(__file__).with_name("records.json.gz")
    result = json.loads(gzip.decompress(f.read_bytes()))
    for block in (result["level13"], result["level202"]):
        for record in block.values():
            for i in range(2):
                write = record["first_load_bits"][i]
                extra = record["rewrite_bits_bought"][i]
                residual = record["residual_bits"][i]
                heat = record["dumped_bath_rungs"][i]
                assert write + extra == record["dumped_net_work_rungs"][i]
                assert write + extra - heat == record["returned_net_work_rungs"][i] == residual
                assert heat == record["lowered_bits"][i]
    lens = result["private_work_compatibility"]
    for name in ("centre", "other_wide_owners"):
        tape = lens[name]
        expected = [[2 * n + max(0, n - 4), 2 * n + min(4, n)] for n in range(9)]
        assert tape["count_energy_intervals_in_32nds"] == expected
        non_unique = sum(tape["byte_counts"][1:-1])
        assert tape["ambiguous_from_count"] == non_unique
    same = lens["cross_class_same_count_continuation"]
    assert same["bytes"][0].bit_count() == same["bytes"][1].bit_count()
    measured = [
        sum(2 + (i % 2) for i in range(8) if raw & (1 << i)) for raw in same["bytes"]
    ]
    assert measured == same["energies_in_32nds"] and measured[0] != measured[1]
    for station in result["clocked_reset_work"]:
        for tags, event in station["contrasts"].items():
            assert event["recover_net_work_change"] == [0, 0]
            assert event["dump_net_work_change"][0] > 0
            if tags.startswith("dilation"):
                assert all(low > 0 for low, _ in event["volume_change"])
                assert all(high < 0 for _, high in event["dump_pressure_secants"])
            else:
                assert all(low < 0 < high for low, high in event["volume_change"])
                assert event["dump_pressure_secants"] is None
    print("Verified both reset sinks, bit-position ambiguities and held work interval signs.")


if __name__ == "__main__":
    main()
