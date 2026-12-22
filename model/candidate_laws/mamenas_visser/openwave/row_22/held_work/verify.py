"""Decode offered starts, residual work and pairing directly from the receipt."""

from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def tag_fidelity(banks, n):
    assert len(banks) == 4
    assert all(sum(map(sum, bank)) == n for bank in banks)
    same = sum(sum(bank[i][i] for i in range(3)) for bank in banks)
    return (same / n - 1) / 3


def verify():
    d = json.loads((HERE / "records.json").read_text())
    paths = d["cooldown_path_order_by_incoming_rung"]
    for rung, words in enumerate(paths):
        for residual, signs, stores in words:
            assert residual + sum(stores) == rung
            assert len(signs) == len(stores) == 4
    n_cohorts = 0
    for label, placement in d["placements"].items():
        assert placement["half_return_ticks"] == (2 if label == "near" else 3)
        assert len(placement["endpoint_booking_tapes"]) == 2
        for elapsed, panel in placement["arms_by_wait_sweeps"].items():
            coherent, copied = [
                panel["arms"][name]["work_and_pair_records"]
                for name in ("coherent", "copied")
            ]
            for a, b in zip(coherent, copied, strict=True):
                assert (
                    a["trace_pair_fidelity_interval"][0]
                    > b["trace_pair_fidelity_interval"][1]
                )
            if label == "far" and elapsed == "128":
                assert all(
                    c["joint_rung_product"][0] > 0.38
                    for c in panel["paired_station_differences"]
                )
            for arm in panel["arms"].values():
                for station in arm["work_and_pair_records"]:
                    upstream = station["original_stops_and_received_prefixes"]
                    assert sum(upstream) == d["original_starts"]
                    if label == "near":
                        assert upstream[4] == 0
                    n = sum(upstream[5:])
                    prep = station["independent_preparation_rungs"]
                    assert sum(map(sum, prep)) == n
                    assert all(
                        prep[a][b] == 0
                        for a, b in product(range(3), repeat=2)
                        if a + b != 1
                    )
                    hold = station["independent_held_joint_rungs"]
                    assert sum(map(sum, hold)) == n
                    final = station["cooldown_joint_rungs_from_final_ledger"]
                    assert sum(map(sum, final)) == n
                    tables = station["cooldown_path_counts_by_rung_pair"]
                    residual = received = negatives = 0
                    for (a, b), bank in zip(
                        product(range(3), repeat=2), tables, strict=True
                    ):
                        assert sum(bank) == final[a][b]
                        for (x, y), count in zip(
                            product(paths[a], paths[b]), bank, strict=True
                        ):
                            residual += (x[0] + y[0]) * count
                            received += (sum(x[2]) + sum(y[2])) * count
                            negatives += (sum(x[1]) + sum(y[1])) * count
                    assert residual + received == sum(
                        (a + b) * final[a][b] for a, b in product(range(3), repeat=2)
                    )
                    assert residual == station["cooldown_residual_rungs"]
                    assert received == station["cooldown_captured_rungs"]
                    assert (
                        negatives
                        == station["cooldown_negative_signs"]
                        == station["dump_reserve_debit_rungs"]
                    )
                    assert station["recover_reserve_net_rungs"] == 0
                    f = tag_fidelity(station["independent_pair_analyzers"], n)
                    assert (
                        station["trace_pair_fidelity_interval"][0]
                        <= f
                        <= station["trace_pair_fidelity_interval"][1]
                    )
                    n_cohorts += 1
    print(
        f"Decoded {n_cohorts} sampled cohorts and their complete commissioned cooling ledger."
    )


if __name__ == "__main__":
    verify()
