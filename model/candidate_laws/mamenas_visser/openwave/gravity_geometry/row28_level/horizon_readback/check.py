"""Check the horizon comparisons and bound the record alphabet of LSS202."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil
from pathlib import Path

from model.cosmology import C, MPC, PI, PIXEL_AREA, PLANCK_LENGTH
from model.executable_model.spherical_carrier import COSMOLOGICAL_CARRIER


OPENWAVE = Path(__file__).resolve().parents[3]
RUN_RECEIPT = OPENWAVE / "row_11/large_slice/aws_1000_sweep_run.json"
RANGE_RECEIPT = (
    OPENWAVE.parents[2] / "experiments/mamenas_visser_formation/center_release_geometry.json"
)
SCREEN_AREA_PLANCK_UNITS = Fraction(PIXEL_AREA) * COSMOLOGICAL_CARRIER.cells
SCREEN_QUARTER_AREA_NATS = SCREEN_AREA_PLANCK_UNITS / 4


def assigned_screen_area():
    """Evaluate the area first. Use it in the geometry with the horizon identified."""
    area = SCREEN_AREA_PLANCK_UNITS * Fraction(PLANCK_LENGTH)**2
    with localcontext() as context:
        context.prec = 60
        area_m2 = Decimal(area.numerator) / Decimal(area.denominator)
        radius = (area_m2 / (4 * PI)).sqrt()
        curvature = 12 * PI / area_m2
        vacuum_rate = C * MPC / (1000 * radius)
        return {
            "carrier_level": COSMOLOGICAL_CARRIER.level,
            "assigned_proper_screen_area_m2": format(area_m2, ".14E"),
            "areal_radius_of_round_screen_m": format(radius, ".14E"),
            "if_screen_is_the_de_sitter_horizon": {
                "Lambda_m_minus_2": format(curvature, ".14E"),
                "H_Lambda_km_s_Mpc": format(vacuum_rate, ".14E"),
            },
        }


def null_front_controls():
    """Compare three ingoing fronts from the same round sphere over one duration."""
    # Units have c=R₀=1 and Δt=2 log(3/2), giving exact exponential factors.
    recorded = []
    for exponent in (1, 2, 3):
        rate = Fraction(exponent, 2)
        horizon = 1 / rate
        initial_drift = rate - 1
        final = horizon + (1 - horizon) * Fraction(3, 2) ** exponent
        assert final > 0
        assert final - 1 == initial_drift / rate * (Fraction(3, 2) ** exponent - 1)
        recorded.append({
            "rate_in_inverse_time_units": str(rate),
            "initial_areal_drift_in_speed_units": str(initial_drift),
            "final_areal_radius_in_screen_radius_units": str(final),
        })
    assert [row["final_areal_radius_in_screen_radius_units"] for row in recorded] == [
        "1/2", "1", "43/24",
    ]
    return {
        "initial_areal_radius_in_screen_radius_units": 1,
        "elapsed_in_time_units": "2 log(3/2)",
        "integrated_de_sitter_controls": recorded,
    }


def shell_controls():
    """Use areas divided by 4π so the comparison is exact over the rationals."""
    def infer(radius_squared, lapse):
        return radius_squared / (1 - lapse**2)

    first = infer(39**2, Fraction(4, 5))
    held = infer(25**2, Fraction(12, 13))
    changed_clock = infer(39**2, Fraction(3, 5))
    doubled_ruler = infer(78**2, Fraction(4, 5))
    assert first == held == 65**2
    assert changed_clock / first == Fraction(9, 16)
    assert doubled_ruler == 4 * first
    return {
        "first_horizon_area_over_4pi": int(first),
        "held_horizon_area_over_4pi": int(held),
        "changed_clock_area_ratio": str(changed_clock / first),
        "doubled_ruler_area_ratio": int(doubled_ruler / first),
    }


def diamond_controls():
    """Check the area inference and a held duration using rational tanh values."""
    horizon_area = 100
    first = Fraction(1, 2)
    second = 2 * first / (1 + first**2)
    held = 2 * second / (1 + second**2)
    area_t = horizon_area * first**2
    area_2t = horizon_area * second**2
    area_4t = horizon_area * held**2
    assert area_2t * (1 + area_t / horizon_area)**2 == 4 * area_t
    assert 2 * Fraction(5, 8) - 1 == area_t / horizon_area
    assert Fraction(5, 8)**2 == area_t / area_2t
    assert area_2t < 4 * area_t
    exp_minus_four_durations = ((1 - first) / (1 + first))**4
    remainder_bound = 4 * horizon_area * exp_minus_four_durations
    assert 0 <= horizon_area - area_4t <= remainder_bound
    return {
        "area_at_duration_t": int(area_t),
        "area_at_duration_2t": int(area_2t),
        "reconstructed_horizon_area": horizon_area,
        "held_area_at_duration_4t": str(area_4t),
        "area_remainder_bound_at_4t": str(remainder_bound),
    }


def conditional_area_resolution(reference_visits):
    """Bound a direct diamond comparison under one Planck time per visit."""
    whole_visits = ceil(reference_visits)
    # The longer diamond must fit in the clock span. With x = H T/2 for the
    # shorter diamond, 1 - A(2T)/(4 A(T)) <= 2 tanh(x)**2 <= 2 x**2.
    # Use the rational upper bound 22/7 on pi in x**2 <= n**2 * pi/(16 S).
    upper = Fraction(whole_visits**2, 8) * Fraction(22, 7) / SCREEN_QUARTER_AREA_NATS
    reported_upper = Decimal("1.6e-116")
    assert upper < Fraction(reported_upper)
    return {
        "clock_assignment": "one Planck time per reference visit",
        "longer_diamond_span_upper_reference_visits": whole_visits,
        "fractional_area_ratio_deficit_upper": str(reported_upper),
    }


def unsigned_word(value, bits):
    return type(value) is int and 0 <= value < 2**bits


def compare_range_cut(center, visits):
    range_bytes = RANGE_RECEIPT.read_bytes()
    ruling = json.loads(range_bytes)
    source = ruling["archive"]
    first = center["history"][0]
    assert source["owner"] == center["owner"]
    assert source["sweep"] == first["sweep"]
    assert source["sector_word"] == center["sector_word"]
    assert source["comparison_banks"] == first["sign_banks"]
    assert source["two_station_click_words"] == [first["click_word_A"], first["click_word_B"]]
    assert source["center_reference_visits"] == visits[0]
    return {
        "sha256": sha256(range_bytes).hexdigest(),
        "topology_digest": source["topology_digest"],
        "compared_center_sweep": first["sweep"],
        "nonreturning_edges": ruling["nonreturning_native_edges"],
        "fully_ranged_triangles": ruling["triangles_with_all_three_finite_returns"],
        "triangle_violations": ruling["certified_triangle_violations_in_both_banks"],
        "simultaneous_confidence": ruling["matched_copy_instrument"]["simultaneous_confidence"],
    }


def archive_bound(directory):
    manifest = {}
    for line in (directory / "archive.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        manifest[name] = digest
    record_file = directory / "center.records.json"
    record_bytes = record_file.read_bytes()
    assert sha256(record_bytes).hexdigest() == manifest[record_file.name]
    clock_file = directory / "center.clock.json"
    clock_bytes = clock_file.read_bytes()
    assert sha256(clock_bytes).hexdigest() == manifest[clock_file.name]
    record = json.loads(record_bytes)
    clock = json.loads(clock_bytes)
    completion = json.loads((directory / "complete.json").read_bytes())
    receipt_bytes = RUN_RECEIPT.read_bytes()
    receipt = json.loads(receipt_bytes)
    run = receipt["summary"]
    run_keys = (
        "level", "arm", "center", "radius", "halo_radius", "sweeps",
        "topology_digest", "records_sha256",
    )
    for key in run_keys:
        assert completion[key] == record["run"][key] == run[key], key
    assert completion["core_owners"] == run["core_owners"]
    assert clock["source_array_hashes"] == run["records_sha256"]
    assert clock["topology_digest"] == run["topology_digest"]
    assert run["level"] == 202 and run["arm"] == "native"

    center, = record["owners"]
    assert str(clock["owner"]) == center["owner"] == run["center"]
    assert unsigned_word(center["sector_word"], 12)
    assert center["sector_word"] == clock["sector_word"]
    history = center["history"]
    sweeps = run["sweeps"]
    assert len(history) == sweeps
    for sweep, row in enumerate(history, start=1):
        assert row["sweep"] == sweep
        banks = row["sign_banks"]
        assert len(banks) == 33 and all(unsigned_word(bank, 8) for bank in banks)
        a, b = row["click_word_A"], row["click_word_B"]
        assert unsigned_word(a, 12) and unsigned_word(b, 12)
        assert row["coincident_ports"] == [port for port in range(12) if (a & b) >> port & 1]
    visits = clock["clock_port_reference_visits_by_sweep"]
    assert clock["clock_port"] == 0 and len(visits) == sweeps
    assert all(a <= b for a, b in zip(visits, visits[1:]))

    center_bits = 12 + sweeps * (33 * 8 + 2 * 12)
    # Count all 16 bits of each stored word for the pooled ceiling. This also
    # covers contents outside the verified 12-bit center sample.
    pooled_bits = run["core_owners"] * (16 + sweeps * (33 * 8 + 2 * 16))
    assert SCREEN_QUARTER_AREA_NATS > pooled_bits  # log(2) < 1
    with localcontext() as context:
        context.prec = 16
        target_nats = (
            Decimal(SCREEN_QUARTER_AREA_NATS.numerator) / Decimal(SCREEN_QUARTER_AREA_NATS.denominator)
        )
        log_two = Decimal(2).ln()
        center_nats = center_bits * log_two
        pooled_nats = pooled_bits * log_two
        return {
            "topology_digest": run["topology_digest"],
            "run_receipt_sha256": sha256(receipt_bytes).hexdigest(),
            "source_arrays_sha256": run["records_sha256"],
            "center_records_sha256": manifest[record_file.name],
            "center_clock_sha256": manifest[clock_file.name],
            "core_owners": run["core_owners"],
            "sweeps": sweeps,
            "center_reference_visits": visits[-1],
            "matched_center_readings_on_smaller_run": compare_range_cut(center, visits),
            "center_bit_ceiling": center_bits,
            "center_nats_ceiling": str(center_nats),
            "pooled_bit_ceiling_including_word_padding": pooled_bits,
            "pooled_nats_ceiling_including_word_padding": str(pooled_nats),
            "level202_target_nats": str(+target_nats),
            "target_to_pooled_ceiling_ratio": str(target_nats / pooled_nats),
        }


def matched_aperture(archive):
    packets = Path(__file__).resolve().parents[1]
    transport_bytes = (packets / "horizon_diamond_transport/result.json").read_bytes()
    transport = json.loads(transport_bytes)
    area = json.loads((packets / "horizon_diamond_area/result.json").read_bytes())
    capacity = json.loads((packets / "horizon_capacity/result.json").read_bytes())
    census = capacity["complete_core_census"]
    component = json.loads(Path(__file__).with_name("component-result.json").read_bytes())

    assert (
        transport["archive_topology_digest"] == area["archive"]["topology_digest"]
        == census["topology_digest"] == component["topology_digest"] == archive["topology_digest"]
    )
    assert (
        census["owner_order_sha256"] == component["core_owner_bytes_sha256"]
        == archive["source_arrays_sha256"]["owner_bytes"]
    )
    assert (
        census["sector_words_sha256"] == component["core_sector_words_sha256"]
        == archive["source_arrays_sha256"]["words"]
    )
    assert (
        transport["center_records_sha256"] == area["archive"]["records_sha256"]
        == capacity["center_source_sha256"] == archive["center_records_sha256"]
    )
    assert (
        transport["center_clock_sha256"] == area["archive"]["clock_sha256"]
        == archive["center_clock_sha256"]
    )
    assert transport["protocol_sha256"] == area["archive"]["protocol_sha256"]
    assert transport["protocol_sha256"] == capacity["registered_protocol_sha256"]
    assert sha256(transport_bytes).hexdigest() == area["transport_matching"]["receipt_sha256"]

    center = int(transport["center"])
    assert center == int(area["archive"]["owner"])
    offsets = transport["calendar_cut"]["two_way_owner_offsets"]
    samples = capacity["local_replay"]["designated_site_samples"]
    assert {int(sample["owner"]) for sample in samples} == {center + i for i in offsets}
    assert all(0 < sample["source_word"] < 4095 for sample in samples)
    assert capacity["local_replay"]["conditional_completed_federated_writer_bits"] == len(offsets)
    return {
        "two_way_owner_offsets": offsets,
        "eligible_writers_in_aperture": len(offsets),
        "completed_messages_if_all_aperture_receipts_are_pooled": 2 ** len(offsets),
    }


def matched_null_front(archive):
    evidence = Path(__file__).resolve().parents[1]
    precursor_bytes = (evidence / "horizon_null_precursor/result.json").read_bytes()
    ruler_bytes = (evidence / "horizon_null_ruler/result.json").read_bytes()
    precursor = json.loads(precursor_bytes)
    ruler = json.loads(ruler_bytes)
    assert precursor["center"] == ruler["owner"]
    assert precursor["topology_digest"] == ruler["topology_digest"] == archive["topology_digest"]
    assert precursor["protocol_sha256"] == ruler["protocol_sha256"]
    assert (
        precursor["record_sha256"] == ruler["center_records_sha256"]
        == archive["center_records_sha256"]
    )
    assert precursor["clock_sha256"] == ruler["center_clock_sha256"] == archive["center_clock_sha256"]
    return {
        "incoming_material_receipt_sha256": sha256(precursor_bytes).hexdigest(),
        "chord_and_angular_receipt_sha256": sha256(ruler_bytes).hexdigest(),
        "ingoing_null_areal_drift": ruler["ingoing_null_areal_drift"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    args = parser.parse_args()
    archive = archive_bound(args.archive_directory)
    result = {
        "fixed_screen_calibration": assigned_screen_area(),
        "exact_ingoing_front_controls": null_front_controls(),
        "exact_shell_controls": shell_controls(),
        "exact_diamond_controls": diamond_controls(),
        "lss202_fixed_address_record_ceiling": archive,
        "conditional_lss202_diamond_resolution": conditional_area_resolution(
            archive["center_reference_visits"],
        ),
        "matched_archive_aperture": matched_aperture(archive),
        "matched_archive_null_front": matched_null_front(archive),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
