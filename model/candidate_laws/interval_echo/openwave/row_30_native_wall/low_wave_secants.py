"""Test a common exact continuum dispersion using the lowest wall records."""

import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor

from .read_records import HERE, energy, wave

RECEIPT = HERE / "low_wave_secants.json"
SCALE = 10**10


def square(interval):
    lo, hi = map(Fraction, interval)
    if not 0 < lo <= hi:
        raise ValueError("The measured line interval must be positive and ordered")
    return lo * lo, hi * hi


def interval_text(bounds):
    """Round both endpoints outward for reporting and Lean attachment."""
    rounded = (floor(bounds[0] * SCALE), ceil(bounds[1] * SCALE))
    return [f"{Decimal(value).scaleb(-10):.10f}" for value in rounded]


def slope(left, right):
    x0, y0 = left
    x1, y1 = right
    x_lo, x_hi = x1[0] - x0[1], x1[1] - x0[0]
    y_lo, y_hi = y1[0] - y0[1], y1[1] - y0[0]
    if not 0 < x_lo or not 0 < y_lo:
        raise ValueError("Overlapping or reversed line intervals")
    return y_lo / x_hi, y_hi / x_lo


def record_box(line, originals, clock):
    spatial, temporal = line["spatial_read"], line["line_clock"]
    measured_k = wave(spatial, originals)
    measured_frequency = energy(temporal, originals) / clock
    k = spatial["measured_wave_number_from_band_minimum"]
    frequency = temporal["frequency_clock_units"]
    if not (
        k[0] <= measured_k <= k[1] and frequency[0] <= measured_frequency <= frequency[1]
    ):
        raise ValueError("Recomputed spatial or temporal centre escaped its record interval")
    return square(k), square(frequency)


def test_triple(boxes):
    a, b, c = boxes
    first, second = slope(a, b), slope(b, c)
    if second[1] >= first[0]:
        raise ValueError("The speed-squared intervals fail to exclude a common line")
    x, y = a
    offset = y[0] - first[1] * x[1], y[1] - first[0] * x[0]
    held_x, held_y = c
    forecast = offset[0] + first[0] * held_x[0], offset[1] + first[1] * held_x[1]
    gap = first[0] - second[1]
    # Widening each frequency-squared interval by epsilon moves opposite
    # secant endpoints by 2 epsilon divided by their respective x gaps.
    max_first_gap = b[0][1] - a[0][0]
    min_second_gap = c[0][0] - b[0][1]
    slack = gap / (2 / max_first_gap + 2 / min_second_gap)
    return {
        "record_boxes": [
            {"wave_number_squared": interval_text(k), "frequency_squared": interval_text(w)}
            for k, w in boxes
        ],
        "successive_speed_squared": [interval_text(first), interval_text(second)],
        "separation_lower": interval_text((gap, gap))[0],
        "additional_squared_frequency_tolerance_lower": interval_text((slack, slack))[0],
        "offset_squared_from_first_two": interval_text(offset),
        "held_frequency_squared_forecast": interval_text(forecast),
        "held_frequency_squared_record": interval_text(held_y),
    }


def audit():
    raw = (HERE / "records.json").read_bytes()
    record = json.loads(raw)
    originals = record["bank_originals"]
    clock = energy(record["bench"]["clock"], originals)
    panels = {p["dimers"]: p["lines"] for p in record["runs"] if p["reference_load"] == 0}
    return {
        "records_sha256": sha256(raw).hexdigest(),
        "scope": "Exact affine squared dispersion on finite native prefixes without length corrections",
        "prefix_lengths": [8, 6, 4],
        "lowest_line_on_each_prefix": test_triple(
            [record_box(panels[n][0], originals, clock) for n in (8, 6, 4)]
        ),
        "three_lowest_lines_on_eight_dimers": test_triple(
            [record_box(line, originals, clock) for line in panels[8][:3]]
        ),
        "counts_with_resolved_k_at_most_half": {
            str(n): sum(
                row["spatial_read"]["measured_wave_number_from_band_minimum"][1] <= 0.5
                for row in lines
            )
            for n, lines in sorted(panels.items())
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    result = audit()
    if parser.parse_args().check and result != json.loads(RECEIPT.read_text()):
        raise SystemExit("Low-wave secant evidence differs")
    print(json.dumps(result, indent=2))
