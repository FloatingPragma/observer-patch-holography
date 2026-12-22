"""Read the cold-reference line multiplicities of the actual OW-08 arrivals."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...clock_readout import angle_read
from ..matched_clock_wire.__main__ import clock_attachment
from ..observer_time.__main__ import FAMILY, registered_generator
from ..particle_hole.__main__ import references


HERE = Path(__file__).parent
WIRE = HERE.parent / "matched_clock_wire" / "results.json"
CLOCK = HERE.parent / "observer_time" / "results.json"
RECEIPT = HERE / "receipt.json"
LINES = ((1, 1), (1, 2), (0, 1), (0, 2))


def calibrated_intervals(clock):
    """Use the longest registered, unwrapped common-hand exposure."""
    final = str(float(max(clock["exposures"])))
    raw = [[], []]
    for lab in clock["labs"]:
        hand_lo, hand_hi = angle_read(lab["independent_clock_cohorts"]["1"][final]["banks"], FAMILY)
        for band in range(2):
            source_lo, source_hi = angle_read(lab["source_ramsey_cohorts"][str(band)][final]["banks"], FAMILY)
            rate = [source_hi/hand_lo, source_lo/hand_hi]
            stored = lab["common_clock_gap_rates"][f"{band}/{final}"]["gap_per_common_clock_radian_interval_99"]
            np.testing.assert_allclose(rate, stored, atol=2e-12, rtol=0)
            raw[band].append(stored)
    return [[min(pair[0] for pair in raw[band])*rung, max(pair[1] for pair in raw[band])*rung]
            for band, rung in LINES]


def observe_arrivals(wire):
    """Bin archived collection records by fixed pickup and cold-reference line."""
    banks = []
    for seed, lab in wire["labs"].items():
        for level, bank in lab["all_start_collection"].items():
            counts = {wire["geometry"][f"{level}/{port}"]["target"]: [0]*len(LINES) for port in (0, 1)}
            for event, count in zip(wire["terminal_fates"][level], bank["draws"], strict=True):
                source = wire["source_fates"][event["source_fate"]]
                if not (source["charged_pair_input"] and source["dispatch"] and event.get("complete")):
                    continue
                assert event["receiver_excess"] == source["source_clock_excess"] > 0
                hot = source["hot_source"]
                line = tuple(source["source_output"][2*hot:2*hot+2])
                target = wire["geometry"][f"{level}/{hot}"]["target"]
                assert event["payload_position"] == target
                counts[target][LINES.index(line)] += count
            observed = sum(sum(target) for target in counts.values())
            assert observed == bank["qualified_count"] and min(min(row) for row in counts.values()) > 0
            banks.append({"seed": int(seed), "federation_level": int(level), "qualified_counts": counts,
                          "other_original_starts": bank["original_starts"] - observed})
    return banks


def run():
    wire, clock = (json.loads(path.read_bytes()) for path in (WIRE, CLOCK))
    clock_attachment()
    modes, gaps, _ = references()
    generator = registered_generator()
    np.testing.assert_allclose(np.diff(gaps, axis=1), np.repeat(np.array(gaps)[:, 1:2], 2, axis=1),
                               atol=2e-12, rtol=0)
    exact = [float(gaps[band][rung]) for band, rung in LINES]
    common = np.array(exact) / gaps[1][1]
    ratio = (3 + np.sqrt(5))/2
    np.testing.assert_allclose(common, [1, 2, ratio, 2*ratio], atol=2e-12, rtol=0)
    for band, rung in LINES:
        cold = modes[band][:, 0]
        bright = modes[band][:, rung]
        transition = np.outer(bright, cold.conj())
        np.testing.assert_allclose(generator @ transition - transition @ generator,
                                   gaps[band][rung] * transition, atol=2e-12, rtol=0)
    intervals = calibrated_intervals(clock)
    assert all(lo < value < hi for (lo, hi), value in zip(intervals, common, strict=True))
    assert all(left[1] < right[0] for left, right in zip(intervals[:-1], intervals[1:], strict=True))
    return {"source_receipt_sha256": sha256(WIRE.read_bytes()).hexdigest(),
            "clock_receipt_sha256": sha256(CLOCK.read_bytes()).hexdigest(),
            "line_order_sector_and_rung": LINES,
            "gap_per_native_appointment": [round(value, 12) for value in exact],
            "gap_per_common_hand_radian": common.round(12).tolist(), "observed_gap_intervals_99": intervals,
            "maximum_cold_transition_multiplicity_at_one_pickup": 1, "banks": observe_arrivals(wire)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif RECEIPT.read_text() != encoded:
        raise SystemExit("Received line receipt differs from replay")
    print("Verified all OW-08 one-hot arrivals and the four disjoint cold-reference line intervals.")
