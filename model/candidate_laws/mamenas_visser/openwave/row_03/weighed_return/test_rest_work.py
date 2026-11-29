import json

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return import rest_work


def test_rest_only_replay_uses_all_both_labs_and_full_population_denominators():
    data = json.loads((rest_work.HERE / "rest-work.json").read_bytes())
    assert len(data["labs"]) == 2
    count = 0
    for lab in data["labs"]:
        assert set(lab) == {"1", "2", "4", "10", "7"}
        for p, r in lab.items():
            replay = r["native_terminal_replay"]
            count += replay["five_bin_banks"]
            assert replay["maximum_absolute_probability_change"] < 2e-11
            assert (
                replay["maximum_original_count_fraction_residual"]
                < replay["probability_radius"]
            )
            if p == "7":
                assert data["sources"][p]["sector"] == 0 and "modal_read" not in r
                continue
            m = r["modal_read"]
            assert sum(m["counts_plus_axial_minus"]) == 2**20
            assert min(m["counts_plus_axial_minus"]) > 0
            assert (
                m["mean_above_axial_on_principal_word"][0]
                < 0
                < m["mean_above_axial_on_principal_word"][1]
            )
            lo, hi = r["original_angular_clock_interval"]
            assert (
                m["mean_above_lowest_on_principal_word"][0]
                <= lo
                <= hi
                <= m["mean_above_lowest_on_principal_word"][1]
            )
    assert count == 490


def test_energy_conserving_work_pointer_transfers_arbitrary_coherent_material():
    rng = np.random.default_rng(4527)
    for _ in range(12):
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        v /= np.linalg.norm(v)
        g = float(rng.uniform(0.01, 0.85))
        readings = []
        for debit in (0, 1, 2):
            record = rest_work.balanced_loader(v, [0, g, -g], debit)
            assert record["reversible_slots"] == 30
            assert record["max_balance_residual"] < 5e-15
            assert record["unfiltered_material_fidelity"] == 1
            assert record["battery_before"] == [0, 0, 0, 1, 0]
            assert record["battery_after"] == np.eye(5)[3 - debit].tolist()
            readings.append(
                np.dot(
                    np.arange(5),
                    np.subtract(record["battery_before"], record["battery_after"]),
                )
            )
        assert readings == [0, 1, 2]
