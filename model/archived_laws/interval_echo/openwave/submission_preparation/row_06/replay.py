"""Reduce the simultaneous eight-site receiver counts without importing the simulator."""

import json
from math import isclose, log, sqrt
from pathlib import Path


def reduce_setting_banks(hit, trials, comparisons):
    banks = hit["simulated_local_Pauli_comparison"]["banks"]
    signed_agreements = []
    conditional_range = 0.0
    for bank, axis, orientation in zip(
        banks, ("XX", "YY", "ZZ"), (1, -1, 1), strict=True
    ):
        assert bank["axis_pair"] == axis
        counts = bank["counts"]
        assert len(counts) == 8 and min(counts) >= 0 and sum(counts) == trials
        pp, pm, mp, mm = counts[4:]
        admitted = pp + pm + mp + mm
        signed_agreements.append(orientation * (pp + mm - pm - mp) / admitted)
        conditional_range += 4 / (9 * admitted)
    eta = sum(signed_agreements) / 3
    channel = hit["reference_channel_without_global_terminal_drain"]
    lo, hi = channel["single_qubit_depolarizing_eta"]
    radius = sqrt(log(2 * comparisons / 0.01) * conditional_range / 2) + (hi - lo) / 2
    low, high = ((1 + 3 * (eta + s * radius)) / 4 for s in (-1, 1))
    quoted = hit["simulated_local_Pauli_comparison"][
        "simultaneous_99_percent_Bell_overlap"
    ]
    assert all(
        isclose(a, b, abs_tol=1e-12) for a, b in zip((low, high), quoted, strict=True)
    )
    return low, high


def main():
    data = json.loads(Path(__file__).with_name("local_receiver.json").read_bytes())
    trials = data["simulated_original_Starts_per_Pauli_bank"]
    comparisons = data["simultaneous_local_cohort_count"]
    assert data["length"] == 8 and trials == 2**30 and comparisons == 16
    assert [b["sign"] for b in data["signed_branches"]] == [1, -1]
    for branch in data["signed_branches"]:
        reads = branch["free_readouts"]
        assert set(reads) == {"parked", "half_beat", "fixed_wait_149"}
        settings = dict(
            reads, dephased=branch["resolved_energy_then_forgotten_receiver_local"]
        )
        for name, read in settings.items():
            hits = read["simultaneous_signed_charge_and_neighbor_spin"]
            assert {h["spin_site"] for h in hits} == {3, 5}
            intervals, rates = [], []
            for hit in hits:
                assert (
                    hit["charge_site"] == 4
                    and hit["joint_native_excess_on_the_two_receiving_sites"]
                    == branch["sign"]
                )
                bounds = reduce_setting_banks(hit, trials, comparisons)
                channel = hit["reference_channel_without_global_terminal_drain"]
                predicted = channel["Bell_overlap_interval"]
                if name in ("half_beat", "fixed_wait_149"):
                    assert min(bounds[0], predicted[0]) > 0.73
                else:
                    assert max(bounds[1], predicted[1]) < 0.49
                intervals.append(bounds)
                rates.append(hit["joint_gate_probability_per_original_Neel_start"])
            print(
                f"{branch['sign']:+} {name}, joint pass [{min(x[0] for x in rates):.8%}, "
                f"{max(x[1] for x in rates):.8%}], simulated Bell overlap (99%) "
                f"[{min(x[0] for x in intervals):.6f}, {max(x[1] for x in intervals):.6f}]"
            )


if __name__ == "__main__":
    main()
