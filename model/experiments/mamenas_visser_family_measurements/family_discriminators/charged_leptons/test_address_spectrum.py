import json

import numpy as np

from . import __main__ as experiment
from . import detector as d


def test_actual_full_gate_and_repeated_coherent_equality_are_distinct_instruments():
    for a, service, circ, axis, _ in d.enrolled().values():
        m = d.Circuit(a, service, circ, axis)
        p = np.outer(a, a.conj())
        u = np.vdot(circ, service @ circ)
        for n in (1, 3, 24, 96):
            raw = m.transfer(n, 0)
            np.testing.assert_allclose(raw, d.BASIS + (u**n - 1) * p, atol=4e-13)
            assert np.linalg.matrix_rank(raw - d.BASIS, tol=1.0e-12) == 1
            for b in [k for k in (1, 3, 24) if n % k == 0]:
                expected = np.diag((1 + (u**b - 1) * abs(a) ** 2) ** (n // b))
                np.testing.assert_allclose(m.transfer(n, b), expected, atol=4e-13)
        # A successful equality flag has one Kraus operator on the tag, preserving coherence.
        probe = np.outer(a, a.conj())
        k = m.transfer(96, 1)
        accepted = k @ probe @ k.conj().T
        assert abs(accepted[0, 2]) > 0.1
        assert np.linalg.norm(accepted - np.diag(np.diag(accepted))) > 0.1


def test_rank_decisions_full_denominators_and_frequency_holdouts():
    data = json.loads((experiment.HERE / "results.json").read_bytes())
    for geo in data["data"].values():
        for station in geo["stations"]:
            assert (
                station["three_independent_line_control"]["resolved_trace_frequencies"]
                == 3
            )
            regs = station["regimes"]
            assert [
                regs[k]["resolved_trace_frequencies"]
                for k in ("deferred", "1", "64", "512")
            ] == [2, 3, 3, 2]
            for reg in regs.values():
                assert reg["largest_excess_over_held_prediction_bound"] <= 0
                for panel in reg["panels"]:
                    for row in panel["transfer_rows"].values():
                        assert all(
                            sum(v) == d.SHOTS for v in row["plus_minus_unmatched_XY"]
                        )
            for panel in (regs["deferred"]["panels"][1], regs["deferred"]["panels"][3]):
                assert (
                    sum(
                        x > regs["deferred"]["singular_error"]
                        for x in panel["singular_values_of_transfer_minus_identity"]
                    )
                    == 1
                )
            f = regs["1"]["conditional_frequencies"][2]["interval"]
            b = regs["64"]["conditional_frequencies"][2]["interval"]
            assert f[0] > b[1]
            limits = [
                station["controls"][k]["host_frequencies_cadence_64"][2]["interval"]
                for k in ("fixed", "passive_rechart", "active_path_delay")
            ]
            assert max(limits[0][0], limits[1][0]) < min(limits[0][1], limits[1][1])
            assert limits[2][1] < limits[0][0]
            for cur in station["current"].values():
                for name in cur["coherent"]:
                    assert cur["coherent"][name]["visibility"] > 0.60
                    assert cur["intermediate_tag_record"][name]["visibility"] < 0.001
                    for how in cur.values():
                        assert np.all(
                            np.array(how[name]["tag_0_1_2_refused"]).sum(axis=1)
                            == d.SHOTS
                        )
            for cut in station["coincident_loops"].values():
                for pair in cut.values():
                    assert all(
                        sum(v["tag0_to2_each_plus_minus_then_refused"]) == d.SHOTS
                        for v in pair.values()
                    )
                    assert pair["material_2pi_X"]["converted_cohort_interval"][0] > 0.99
                    assert (
                        pair["spin_lift_2pi_X"]["converted_cohort_interval"][1] < -0.99
                    )
                    assert (
                        pair["charge_minus_flux_positive_Y"][
                            "converted_cohort_interval"
                        ][1]
                        < -0.86
                    )
                    assert (
                        pair["charge_minus_flux_negative_Y"][
                            "converted_cohort_interval"
                        ][0]
                        > 0.86
                    )
                    lo, hi = pair["zero_flux_Y"]["converted_cohort_interval"]
                    assert lo <= 0 <= hi
