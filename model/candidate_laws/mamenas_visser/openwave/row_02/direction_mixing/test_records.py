"""Check what a reader can reconstruct from the signed count receipts."""

import cmath
import gzip
import json
from math import asin, hypot, isclose
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.observer_atlas.smart_batch.records import (
    radius,
)

RECEIPT = Path(__file__).with_name("records.json.gz")


def column_totals(rows):
    return [sum(column) for column in zip(*rows, strict=True)]


def check_start_accounting(bank, starts):
    source = [line for sign in bank["source_counts"] for line in sign]
    assert sum(map(sum, source)) == starts
    assert [line[2] for line in source] == list(map(sum, bank["continuation_counts"]))
    return column_totals(bank["continuation_counts"])


def read_phase(banks):
    readings = [bank["clock_counts"] for bank in banks]
    x, y = [(a - b) / (a + b) for a, b in readings]
    bound_x, bound_y = [radius(a + b, 2) for a, b in readings]
    return cmath.phase(complex(x, y)), asin(hypot(bound_x, bound_y) / hypot(x, y))


def check_even_gap(panels, hold, intervals):
    phi_0, eps_0 = panels["0"]
    for k in (1, 2):
        phi_p, eps_p = panels[str(k)]
        phi_m, eps_m = panels[str(-k)]
        center = -cmath.phase(cmath.exp(1j * (phi_p + phi_m - 2 * phi_0))) / (2 * hold)
        eps = (eps_p + eps_m + 2 * eps_0) / (2 * hold)
        lo, hi = intervals[str(k)]
        assert isclose(lo, center - eps, abs_tol=5e-15)
        assert isclose(hi, center + eps, abs_tol=5e-15)


def test_same_start_records_rebuild_clock_and_work():
    data = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    starts = data["starts_per_bank"]
    for source in data["routes"]:
        for circuit in source["circuits"]:
            size = len(circuit["loop"])
            for stop in circuit["stops"].values():
                assert (
                    stop["native_schedules"][0]["bookings"]
                    != stop["native_schedules"][1]["bookings"]
                )
                for station in stop["stations"]:
                    for mode, report in station["modes"].items():
                        copied = data["modes"][mode][2]
                        for bank in report["material_bright_reads"].values():
                            _, dark, bright = check_start_accounting(bank, starts)
                            rate = bright / (dark + bright)
                            lo, hi = bank["interval"]
                            assert lo <= rate <= hi
                        for periods, reading in report["clock_comparisons"].items():
                            hold = int(periods)
                            phase = {}
                            for k, item in reading["clock_reads"].items():
                                assert item["winding_bins_on_completion"] == [
                                    int(k),
                                    -int(k),
                                ]
                                stops = item["stopped_columns"]
                                tags = item["clock_column_route_tags"]
                                assert len(tags) == (2**hold if copied else 1)
                                for label, rungs in stops:
                                    name, epoch = label[:2]
                                    expected = (
                                        (epoch + 1) * (size - 1)
                                        if name == "dark"
                                        else (
                                            epoch * (size - 1)
                                            + label[2]
                                            + (name == "stay")
                                        )
                                    )
                                    assert rungs == expected
                                    assert len(label[-1]) == (
                                        epoch + 1 if copied else 0
                                    )
                                for bank in item["clock_banks"]:
                                    counts = check_start_accounting(bank, starts)
                                    rejected = counts[: len(stops)]
                                    kept = counts[len(stops) :]
                                    assert bank["clock_counts"] == [
                                        sum(kept[::2]),
                                        sum(kept[1::2]),
                                    ]
                                    assert bank["borrowed_and_recovered_rungs"] == (
                                        sum(
                                            n * r
                                            for n, (_, r) in zip(
                                                rejected, stops, strict=True
                                            )
                                        )
                                        + hold * (size - 1) * sum(kept)
                                    )
                                phase[k] = read_phase(item["clock_banks"])
                            check_even_gap(phase, hold, reading["even_gap"])
                    native = station["single_native_word"]
                    starts_native = data["single_native_word_starts"]
                    for record in native["sign_gate_comparison"].values():
                        assert sum(record["counts"]) == starts_native
                    for periods, comparison in native["clock_and_sign_records"].items():
                        phase = {}
                        for k, item in comparison["winding"].items():
                            for bank in item["clock"]:
                                assert (
                                    sum(bank["clock_counts"]) + sum(bank["first_minus"])
                                    == starts_native
                                )
                            phase[k] = read_phase(item["clock"])
                        check_even_gap(phase, int(periods), comparison["even_gap"])
