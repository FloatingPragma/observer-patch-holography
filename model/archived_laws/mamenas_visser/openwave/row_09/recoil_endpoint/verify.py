"""Recount the two-material recoil endpoint from original denominators, using stdlib."""

from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def inside(x, bounds):
    assert bounds[0] - 2e-11 <= x <= bounds[1] + 2e-11, (x, bounds)


def check(r):
    assert r["light_mass_established"] is False
    for station in r["labs"].values():
        for ns, board in station["board"].items():
            n = int(ns)
            for w, counts in board["launch_fourier_counts"].items():
                assert counts[int(w) % n] == sum(counts) == 2**22
            for tag, src in board["readouts"].items():
                arm, ws = tag.split("/")
                j = int(ws) % n
                total = src["original_launches"]
                assert total == sum(src["starts_by_sign_word"]) == 2**22
                coarse = src["donor_released_by_other_f_donors_displaced"]
                assert sum(map(sum, coarse)) == total
                m = src["admitted"]
                assert m == sum(src["admitted_by_sign_word"]) == coarse[1][0]
                gate = sum(src["donor_census_by_sign_word"])
                assert gate == m + src["donor_census_with_vacuum_collector"]
                if arm == "cold":
                    assert gate == coarse[0][0] and gate > 0
                    inside(2.0 ** (1 - n), src["donor_census_fraction_99"])
                else:
                    assert gate == m
                counts = src["joint_donor_index_receiver_index_receiver_rung"]
                sums = [0] * n
                bulk = [[0] * 4 for _ in range(n // 2 + 1)]
                for a, donor in enumerate(counts):
                    for b, energy in enumerate(donor):
                        sums[(a + b) % n] += sum(energy)
                        for i, x in enumerate(energy):
                            bulk[min(b, n - b)][i] += x
                assert sums == src["cyclic_sum_counts"] and sum(sums) == m
                if arm in ("ordinary", "cold"):
                    assert m == 0
                    continue
                inside(2.0**-n, src["admission_99"])
                expected = 2 if arm == "energy_pulse" else 1
                for b, counts in enumerate(bulk):
                    assert (
                        counts
                        == src["receiver_absolute_index"][str(b)]["counts_by_rung"]
                    )
                    assert counts[expected] == sum(counts) > 0
                if arm in ("address_read", "incoherent", "single_address"):
                    inside(1 / n, src["correct_sum_99"])
                elif arm == "raw_frame":
                    inside(src["predicted_correct_sum"], src["correct_sum_99"])
                    assert src["correct_sum_99"][1] < 0.4
                else:
                    inside(src["predicted_correct_sum"], src["correct_sum_99"])
                    assert src["correct_sum_99"][0] > 0.998
                if arm == "coherent" and not j:
                    assert (
                        0
                        < src["conditional_max_one_index_energy_equivalent_per_rung"]
                        < 0.045
                    )
        for arm, meter in station["five_owner_charge"].items():
            for sign, raw in meter.items():
                n = sum(raw["rotor_bins"])
                assert n + raw["no_output"] == 2**22
                assert (
                    raw["rotor_bins"][(3 * int(sign) if arm == "unit" else 0) % 41] == n
                )


if __name__ == "__main__":
    data = (HERE / "results.json").read_bytes()
    check(json.loads(data))
    print(
        "Recounted all 40 two-material recoil banks and charge standards.",
        sha256(data).hexdigest(),
    )
