"""Time two threshold crossings of a tagged pulse on the same receiver's hand."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

import numpy as np

from ...row_03.local_clock_fringe.observer_readout import BUDGET, SHOTS, decode_clock
from .gain_interval import continuous_control

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1] / "row_26/instrumented_survey/wide-readings.json"
NATIVE = HERE / "native.json"
RECEIPT = HERE / "receiver-clock.json"
LOW, HIGH = Q(1, 1000), Q(1, 100)
MICRO = 10**6


def decode_bank(bank):
    """Intersect the two calibrated phase lifts at each local appointment."""
    counts = np.asarray(bank["hits"])
    if counts.ndim != 3 or counts.shape[1:] != (2, 2):
        raise ValueError("Expected two quadratures at each of two gaps")
    if not np.issubdtype(counts.dtype, np.integer) or np.any((counts < 0) | (counts > SHOTS)):
        raise ValueError("Invalid clock counts")
    phases, widths = decode_clock(counts)
    bands = [(max(row - widths), min(row + widths)) for row in phases]
    if any(low > high for low, high in bands):
        raise ValueError("Clock modes disagree")
    return bands


def intervals(bands, start, stop):
    if start == stop:
        return [0, 0]
    return [
        floor(MICRO * (bands[stop][0] - bands[start][1])),
        ceil(MICRO * (bands[stop][1] - bands[start][0])),
    ]


def first_marks(series, low, high):
    """Each comparator latches when the magnitude reaches its threshold."""
    if not 0 < low < high:
        raise ValueError("Expected ordered positive thresholds")
    return [next((i for i, v in enumerate(series) if abs(v) >= t), None)
            for t in (low, high)]


def first_hit_windows(series):
    """All pairs (previous maximum, new maximum] that open a comparator."""
    previous = Q(0)
    windows = []
    for i, value in enumerate(series):
        level = abs(value)
        if level > previous:
            windows.append((i, previous, level))
            previous = level
    return windows


def gain_bound(series, hand, observed):
    """Supremum of high/low across clock-compatible rises at any absolute gain.

    Every threshold first detected at i exceeds the previous running maximum.
    No scale-independent bound exists if that maximum is zero and the higher
    threshold is reached at a compatible appointment.
    """
    windows = first_hit_windows(series)
    compatible = []
    for start, previous, _ in windows:
        for stop, _, height in windows:
            if stop < start:
                continue
            lower, upper = intervals(hand, start, stop)
            if lower <= observed[1] and observed[0] <= upper:
                compatible.append((start, stop, height / previous if previous else None))
    maximum = None
    if compatible and all(bound is not None for _, _, bound in compatible):
        maximum = max(bound for _, _, bound in compatible)
    return {
        "compatible_crossing_pairs": [[p, q, str(r) if r is not None else None]
                                      for p, q, r in compatible],
        "supremum_threshold_ratio": str(maximum) if maximum is not None else None,
    }


def analyse(survey, native):
    banks = survey["replay"]["clock_banks"]
    stations = [station for station, _, _ in survey["archive"]["installations"]]
    if ([bank["station"] for bank in banks] != stations or native["stations"] != stations or
        native["head_edges"] != [edge for _, _, edge in survey["archive"]["installations"]]):
        raise ValueError("Clock and optical survey stations differ")
    windows = [decode_bank(bank) for bank in banks]
    network = []
    for i, sender in enumerate(stations):
        for j, receiver in enumerate(stations):
            if i == j:
                continue
            record = {"sender": sender, "receiver": receiver}
            hand = windows[j]
            for field in ("signed", "changed_signed"):
                samples = native[field][i]
                if len(samples) < len(hand):
                    raise ValueError("Transfer record ends before the clock window")
                series = [Q(row[j]) for row in samples[:len(hand)]]
                start, stop = first_marks(series, LOW, HIGH)
                rise = None if stop is None else intervals(hand, start, stop)
                record[field] = {"first_crossings": [start, stop], "elapsed_micro": rise}
            network.append(record)
    observed = network[0]["signed"]["elapsed_micro"]
    hand = windows[1]
    traces = [[Q(row[1]) for row in native[key][0][:len(hand)]]
              for key in ("signed", "changed_signed")]
    constraint = gain_bound(traces[1], hand, observed)
    possible = []
    for stop in range(len(hand)):
        for start in range(stop + 1):
            low, high = intervals(hand, start, stop)
            if low <= observed[1] and observed[0] <= high:
                possible.append((start, stop))
    family = continuous_control(survey["archive"], possible, *traces)
    return {
        "receiver_clock_unit": "one millionth of the calibrated hand unit",
        "flux_thresholds_in_e_over_3": [str(LOW), str(HIGH)],
        "appointments_per_receiver": [len(hand) for hand in windows],
        "shots_per_quadrature": SHOTS,
        "joint_clock_coverage_at_least": str(1 - len(banks) * Q(str(BUDGET))),
        "directed_receiver_records": network,
        "gain_control": {
            "sender": stations[0], "receiver": stations[1], **constraint, **family,
        },
    }


def run():
    survey, native = [p.read_bytes().replace(b"\r\n", b"\n") for p in (SURVEY, NATIVE)]
    source_digest = sha256(survey).hexdigest()
    optical_data = json.loads(native)
    if source_digest != optical_data["survey_sha256_lf"]:
        raise ValueError("Optical acquisition used a different survey")
    return {
        "survey_sha256_lf": source_digest,
        "native_sha256_lf": sha256(native).hexdigest(),
        **analyse(json.loads(survey), optical_data),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
    elif result != json.loads(RECEIPT.read_bytes()):
        raise SystemExit("Local clock receipt differs")
    print("Verified the five receivers' threshold timings.")
