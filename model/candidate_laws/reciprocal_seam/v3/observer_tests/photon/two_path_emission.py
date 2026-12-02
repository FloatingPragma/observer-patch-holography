"""Can Level 202 observer 0 time the booked photon lead on its near and far paths?"""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....coupled.spin_test.archive import random_words
from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ....experiments.neutral_current.native_preparation import TABLE_HASH
from ....openwave.row_28.beacon_area.measure import booked_link
from ....openwave.row_28.clocked_waist_ambiguity import (
    STOP, closed_paths, inventory, relay, transcript_digest,
)
from ....openwave.row_28.waist_test.measure import clock_panel
from ....openwave.row_30.cross_level import (
    RUNS, central_reads, enrolled_graph, level202_rows, require,
)


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "two-path-emission.json"


def held_stock_panel(source, row, probabilities, seed):
    """Replay the declared stock probabilities with the source's original two draws."""
    booking = booked_link(source, row)
    source_row = row(source)[1]
    chart, original_trial, original_analyzer = map(int, source_row[[24, 29, 30]])
    address = np.array([source], dtype=np.uint64)
    thresholds = [
        (int(random_words(seed, address, stream)[0]) >> 11) * 2.0**-53
        for stream in (50, 51)
    ]
    # The launched instrument uses matched draws across words at each analyzer.
    # Array axes are trial, analyzer and raw/corrected arm.
    outcomes = np.clip(probabilities[chart], 0, 1) > thresholds
    baseline = outcomes[original_trial, original_analyzer].astype(int).tolist()
    require(baseline == booking["source_return_bits_raw_corrected"],
            "The original detector reading failed to reproduce")
    peer = booking["receiver"]
    peer_slot = row(peer)[0].index(source)
    copies = 8 | (outcomes[:, :, 0].astype(int) << 1) | outcomes[:, :, 1].astype(int)
    require(copies[original_trial, original_analyzer] == row(peer)[1][37 + peer_slot],
            "The source intervention instrument failed its original booked-copy control")

    changes = outcomes[1:] != outcomes[0]
    corrected_treatments = np.argwhere(changes[:, :, 1])
    witness = None
    if corrected_treatments.size:
        first_trial, analyzer = map(int, corrected_treatments[0])
        trial = first_trial + 1  # table index zero is idle
        witness = {"trial": trial, "analyzer": analyzer,
                   "idle_booked_copy_byte": int(copies[0, analyzer]),
                   "intervention_booked_copy_byte": int(copies[trial, analyzer])}
    return {
        "source_offset": source,
        "booked_peer_offset": peer,
        "booked_peer_receiving_slot": peer_slot,
        "realized_trial_and_analyzer": [original_trial, original_analyzer],
        "realized_booked_copy_byte": booking["receiving_copy"],
        "word_analyzer_pairs_versus_matched_idle": int(changes.shape[0] * changes.shape[1]),
        "changed_raw_bit": int(changes[:, :, 0].sum()),
        "changed_corrected_bit": int(changes[:, :, 1].sum()),
        "changed_booked_copy_byte": int(np.count_nonzero(copies[1:] != copies[0])),
        "first_changed_corrected_bit_control": witness,
    }


def measure(material, tables):
    directory = RUNS / "level202-r3000"
    receipt = json.loads((directory / "level202-central.json").read_text())
    base = int(receipt["key_offset_base"])
    home = int(receipt["observer_native_address"]) - base
    reader = level202_rows(material, receipt)

    def row(owner):
        return reader(np.uint64(owner))

    neighbors = enrolled_graph(row)
    depths = inventory(home, neighbors)
    original = central_reads(directory / receipt["journal"], receipt, max_version=STOP)
    # The existing tag instrument forwards on recorded productive dependencies.
    # The relay's hypothetical flight argument imposes no additional delay here.
    observed, successors, event_count, _ = relay(home, depths, row, neighbors, lambda *_: 0)
    require(original == observed, "The reconstructed journal differs from the released central records")
    direct, loops = closed_paths(home, successors)
    row28 = RUNS.parents[1] / "openwave/row_28"
    previous = json.loads((row28 / "clocked-waist-ambiguity.json").read_text())
    transcript = transcript_digest(observed, direct, loops)
    require(transcript == previous["curvature_models"][0]["joint_observation_sha256"],
            "The concrete near/far services no longer match the certified relay transcript")
    timing = clock_panel(STOP, 202)
    deposited = json.loads((row28 / "waist_test/results.json").read_text())
    require(timing == deposited["level202_certified_window"]["added_local_clock_readout"],
            "The local meter failed to reproduce its registered pulse readouts")
    ticks = timing["measured_pulse_equivalents"]

    # Use booking fields and actual return stages only, before reading any trial response.
    eligible = defaultdict(list)
    for source, duration in direct:
        source_row = row(source)[1]
        if duration is not None and source_row[22] == 1 and source_row[2] == 1:
            eligible[duration].append(source)
    stages = sorted(eligible)[:2]
    require(len(stages) == 2, "Two distinct booked held-stock return paths are required")

    table = tables.read_bytes()
    require(sha256(table).hexdigest() == TABLE_HASH, "Native response table differs")
    probabilities = np.frombuffer(table, dtype="<f8", offset=NUMERIC_OFFSET,
                                  count=PROBABILITIES).reshape(120, 157, 24, 2)
    home_row = row(home)[1]
    require(home_row[22] != 1 and list(home_row[37:40]) == [255, 255, 255],
            "The named central receiver has an original material booking or peer copy")
    panels = []
    for stage in stages:
        source = min(eligible[stage])  # deterministic tie break
        panel = held_stock_panel(source, row, probabilities, receipt["base_seed"])
        require(panel["booked_peer_offset"] != home, "A booked copy reaches observer 0")
        panels.append({
            **panel,
            "source_address": str(base + source),
            "source_initial_fact_arrival_version": observed[source][0],
            "central_ingress_slot_for_initial_fact": observed[source][1],
            "added_service_return_version": stage,
            "local_elapsed_pulses_on_added_service": round(ticks[stage] - ticks[0], 5),
        })
    return {
        "schema": "reciprocal-seam-v3.level202-two-path-emission.v1",
        "receiver_offset": home,
        "receiver_address": receipt["observer_native_address"],
        "receiver_original_stock_code": int(home_row[2]),
        "receiver_original_terminal_status_code": int(home_row[22]),
        "receiver_original_peer_copy_bytes": home_row[37:40].tolist(),
        "original_center_receipts_replayed": len(observed),
        "productive_ancestor_events": event_count,
        "added_service_and_original_fact_digest": transcript,
        "responding_booked_held_sources_by_added_service_duration": {
            str(duration): len(sources) for duration, sources in sorted(eligible.items())
        },
        "selection": "Two shortest distinct central tagged-service returns with a booked held-stock source; lowest address breaks a tie, before testing words.",
        "panels": panels,
        "added_service_difference_in_measured_pulses": round(ticks[stages[1]] - ticks[stages[0]], 5),
        "booked_copy_writes_to_central_receiver_under_trial_interventions": 0,
        "near_far_candidate_difference_pulses": None,
        "near_far_certified_null_reference_difference_pulses": None,
        "candidate_speed_over_c": None,
        "scope": "Conditional native terminal replay on fixed grants, charts and detector draws. The held-stock bit writes only to its booked peer. These terminal interventions preserve the initial sharp-load journal and enrollment. The timed service tags are added instrumentation; their return duration includes comparison and acknowledgment. No timed free electromagnetic or independent null arrival was read on either path.",
        "input_sha256": {
            "native_response_table": TABLE_HASH, "central_journal": receipt["journal_file_sha256"],
            **{name: receipt["inputs_sha256"][name] for name in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(measure(args.material, args.tables), indent=2) + "\n"
    if args.verify:
        require(result == RECEIPT.read_text(), "The near/far emission receipt differs")
    else:
        print(result, end="")
