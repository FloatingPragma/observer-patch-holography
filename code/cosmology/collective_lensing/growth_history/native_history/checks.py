"""Targeted checks of the native history and identifiability boundaries."""

from fractions import Fraction as Q
import json

from . import measure


def run():
    history = json.loads((measure.HERE / "results.json").read_text())
    records = json.loads((measure.HERE / "records.json").read_text())
    embeddings = json.loads((measure.HERE / "embeddings.json").read_text())
    h = history["histories"]
    rows = h["watched"]
    assert sum(row["words"] for row in h["source_classes"]) == 3932
    assert [row["words"] for row in h["source_classes"]] == [27, 884, 2110, 884, 27]
    assert sum(Q(row["initial_weight"]) for row in h["source_classes"]) == 1
    assert h["stationary_population_power_multiplier_equal_time"] == 1
    assert h["temporal_covariance_is_a_separate_observable"]
    assert Q(h["stationary_lag_limit"]) > 0
    assert 0.23106 < h["stationary_lag_fraction_of_zero_lag"] < 0.23107
    for row in rows.values():
        assert row["flag_mean"] == h["flag_probability"]
        assert row["equal_time_flag_variance"] == h["equal_time_flag_variance"]
        assert (
            row["source_minus_original_relay_interval"][4]
            == row["source_minus_original_relay_interval"][5]
        )
    assert Q(rows["16"]["source_minus_original_relay_interval"][4][0]) > 0
    assert Q(rows["1024"]["source_minus_original_relay_interval"][4][1]) < 0
    assert Q(rows["4096"]["source_reference_TV_upper"]) < Q(6, 10**9)
    assert (
        Q(rows["4096"]["within_fuel_memory_interval"][0])
        <= 0
        <= Q(rows["4096"]["within_fuel_memory_interval"][1])
    )
    assert all(x == 0 for x in rows["16"]["original_against_original_null"])
    assert (
        h["exchange_only"]["source_relay_contrast_constant"]
        == rows["0"]["source_minus_original_relay"]
    )
    assert records["stationary_births"]["exchange_only_control"]["flags_changed"] == 0
    assert abs(sum(records["error_budget"].values()) - 0.01) < 1e-15
    assert records["joint_coverage_lower"] == 0.99
    for row in records["held_lag"]["rows"].values():
        assert row["fuel_record_changes"] == 0
        assert (
            row["held_covariance_interval"][0]
            <= row["predicted_covariance"]
            <= row["held_covariance_interval"][1]
        )
    for row in records["relay_endpoints"]["rows"]["16"]["differences"].values():
        assert row["held_difference_interval"][0] > 0
    null = records["relay_endpoints"]["null_original_against_original"][
        "difference_interval"
    ]
    assert null[0] <= 0 <= null[1]
    assert history["clock"]["coherent_two_echo_return"] > 0.99999999999
    assert Q(history["clock"]["monitored_two_echo_return"]) == Q(1, 2)
    assert embeddings["local_likelihood_ratio_between_embeddings"] == 1
    assert embeddings["ACT_ten_band_prediction"] == [None] * 10
    forecasts = {r["embedding"]: r for r in embeddings["rows"] if r["redshift"] == 0}
    assert (
        forecasts["slow_slots"]["third_contact_relay_contrast_interval_float"][0]
        > forecasts["fast_slots"]["third_contact_relay_contrast_interval_float"][1]
    )
    assert (
        forecasts["changed_epoch"]["third_contact_relay_contrast_interval_float"][0]
        > forecasts["slow_slots"]["third_contact_relay_contrast_interval_float"][1]
    )
    print(
        "Six native history checks passed: exact class law, persistent correlation, signed relay, retained banks, clock controls, cosmic identifiability."
    )


if __name__ == "__main__":
    run()
