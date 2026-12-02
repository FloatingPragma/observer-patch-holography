"""Replay the earliest tagged returns for the near and far booked sources at observer 0."""
import argparse
from collections import deque
from hashlib import sha256
import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np

from ...clocks.audit import GAP, SWING, UNIT
from ....openwave.row_28.clocked_waist_ambiguity import (
    STOP, closed_paths, inventory, relay, transcript_digest,
)
from ....openwave.row_28.waist_test.measure import clock_panel
from ....openwave.row_30.cross_level import (
    RUNS, central_reads, enrolled_graph, level202_rows, require,
)


def earliest_path(successors, start, destination):
    """One deterministic earliest trail in the upper tip's actual supplier history."""
    previous = {start: None}
    pending = deque([start])
    while pending:
        event = pending.popleft()
        if event[0] == destination:
            trail = [event]
            while previous[trail[-1]] is not None:
                trail.append(previous[trail[-1]])
            return trail[::-1]
        # All supplier edges advance one appointment. Sorting only breaks ties.
        for child in sorted(successors[event]):
            if child not in previous:
                previous[child] = event
                pending.append(child)
    raise ValueError("No recorded return within the upper tip")


def audit(material):
    folder = RUNS / "level202-r3000"
    metadata = json.loads((folder / "level202-central.json").read_text())
    home = int(metadata["observer_native_address"]) - int(metadata["key_offset_base"])
    registered = central_reads(folder / metadata["journal"], metadata, max_version=STOP)
    owner_row = level202_rows(material, metadata)

    def row(owner):
        return owner_row(np.uint64(owner))

    neighbors = enrolled_graph(row)
    owners = inventory(home, neighbors)
    # Zero extra transit delay means earliest eligible snapshot read in this
    # protocol. No distance, light speed or physical flight time is injected.
    reads, successors, events, _ = relay(home, owners, row, neighbors, lambda a, b: 0)
    require(reads == registered, "Mismatch with native central journal")
    returns, pairs = closed_paths(home, successors)
    clock = clock_panel(STOP, 202)
    measured = clock["measured_pulse_equivalents"]
    reports = []
    for target_pulses in (2, 4):
        sources = [s for s, end in returns if end == target_pulses and row(s)[1][22] == 1]
        require(len(sources) == 1, "Expected one granted material source on this return shell")
        source = sources[0]
        outward = earliest_path(successors, (home, 0), source)
        back = earliest_path(successors, outward[-1], home)
        distance = owners[source]
        require(back[-1][1] == target_pulses == 2 * distance, "Return misses the graph causal bound")
        trail = outward + back[1:]
        for (a, start), (b, end) in zip(trail, trail[1:]):
            require(end == start + 1 and b in neighbors(a).values(), "Unverified seam in trail")
        serial = json.dumps(trail, separators=(",", ":")).encode()
        reports.append({
            "reflector_key_offset": source,
            "enrolled_one_way_hops": distance,
            "original_central_read_version_slot_load": reads[source],
            "tag_outward_owner_offset_and_local_version": outward,
            "tag_return_owner_offset_and_local_version": back,
            "roundtrip_trail_sha256": sha256(serial).hexdigest(),
            "elapsed_central_pulse_ordinals": target_pulses,
            "elapsed_measured_central_hand_pulses": measured[target_pulses] - measured[0],
        })
    trials = clock["preparations_per_axis"]
    # Reuse the larger predeclared five-carrier family of 170 quadrature bins.
    click_error = sqrt(log(2 * 170 / 0.01) / (2 * trials))
    two_read_error = 2 * asin(sqrt(2) * click_error / SWING) / (UNIT * GAP)
    delta = reports[1]["elapsed_measured_central_hand_pulses"] - reports[0]["elapsed_measured_central_hand_pulses"]
    return {
        "observer_key_offset": home,
        "version_limit": STOP,
        "original_central_readings_checked": len(reads),
        "productive_causal_past_events": events,
        "original_central_journal_sha256": metadata["journal_file_sha256"],
        "input_sha256": {name: metadata["inputs_sha256"][name]
                         for name in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        "joint_replay_sha256": transcript_digest(reads, returns, pairs),
        "paths": reports,
        "tag_far_minus_near_in_pulse_ordinals": 2,
        "tag_far_minus_near_in_measured_pulses": round(delta, 5),
        "simultaneous_99pct_counting_error_per_measured_difference": two_read_error,
        "reference_scope": "The added immediate tag reply saturates the native enrolled-hop bound. The clock pulses once per productive central appointment. An independently established physical null reference is absent from these trails.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(audit(args.material), indent=2) + "\n"
    if args.verify:
        require(output == Path(__file__).with_name("two-path-routes.json").read_text(), "Route replay differs")
    else:
        print(output, end="")
