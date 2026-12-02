"""Read repeated local hand marks carried by productive comparisons on three Level 202 links."""
import argparse
from bisect import bisect_right
from collections import Counter
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_readout import slice_journal
from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import RUNS, enrolled_graph, level202_rows, require
from model.candidate_laws.reciprocal_seam.v3.clocks.audit import GAP, SWING, UNIT, pulse_probabilities

HERE = Path(__file__).resolve().parent
STOP = 64
COPIES = 2**23
SEED = 202612028
HANDS = 5  # three independently sampled beacons plus two central duty settings
FREQUENCY_ERROR = sqrt(log(2 * HANDS * (STOP+1) * 2 / 0.01) / (2*COPIES))
PHASE_ERROR = asin(sqrt(2)*FREQUENCY_ERROR/SWING)


def local_readings(owner, row, enrolled):
    """Earliest source, reported value and native supplying slot for one receiver."""
    readings = {owner: (0, 3, int(row(owner)[1][0]))}
    front = {peer: slot for slot, peer in sorted(enrolled(owner).items())}
    for version in range(1, STOP+1):
        require(bool(front), "Station sealed before test window")
        for key, slot in front.items():
            readings[key] = (version, slot, int(row(key)[1][0]))
        new = {}
        if version < STOP:
            for key, slot in sorted(front.items(), key=lambda item: item[1]):
                for peer in enrolled(key).values():
                    if peer not in readings:
                        new.setdefault(peer, slot)
        front = new
    return readings


def transfers(recipient, supplier, incoming_slot):
    stages = Counter()
    for tag, (v, slot, value) in recipient.items():
        if slot != incoming_slot:
            continue
        previous, _, prior_value = supplier[tag]
        require(previous == v-1 and prior_value == value, "Cited supplier lacks the same fact")
        stages[v] += 1
    return sorted(stages), sum(stages.values())


def hand(rng, duty):
    pulses = duty*np.arange(STOP+1)
    clicks = rng.binomial(COPIES, pulse_probabilities(pulses, GAP))
    axes = clicks/COPIES - 1/6
    phases = np.unwrap(np.arctan2(axes[:, 1], axes[:, 0]))
    require(np.all(np.diff(phases) > 0) and np.max(np.diff(phases)) + 2*PHASE_ERROR < pi,
            "Monotone hand cannot be unwrapped on the stated calibration")
    relative = phases - phases[0]
    turns = np.floor(relative/(2*pi)).astype(int)
    marks = list(map(int, np.flatnonzero(np.diff(turns) == 1) + 1))
    margin = np.abs(relative - np.rint(relative/(2*pi))*2*pi)
    require(np.all(margin[1:] > 2*PHASE_ERROR), "An emission decision is ambiguous")
    return {"duty": duty, "clicks": clicks.tolist(), "phase": phases, "marks": marks}


def next_receipt(stages, launch):
    i = bisect_right(stages, launch)
    return stages[i] if i < len(stages) else None


def mark_delivery(source_address, emission_stages, inbound):
    """Attach identities to source snapshots and literally copy them at productive reads."""
    written, received = {}, {}
    for stage in range(STOP+1):
        if stage in inbound:
            for identity, emission in written.items():
                received.setdefault(identity, (emission, stage))
        if stage in emission_stages:
            number = emission_stages.index(stage) + 1
            written[(source_address, number)] = stage
    return received


def matched_ratio(source_phases, receiver_phases, matches):
    vs, vr = matches[0]
    ws, wr = matches[-1]
    source_delta = float(source_phases[ws]-source_phases[vs])
    received_delta = float(receiver_phases[wr]-receiver_phases[vr])
    err = 2*PHASE_ERROR
    require(source_delta > err and received_delta > err, "Period below resolution")
    return {"source_elapsed_radians": round(source_delta, 8),
            "received_elapsed_radians": round(received_delta, 8),
            "ratio_from_measured_quadratures": round(source_delta/received_delta, 8),
            "simultaneous_99_percent_bounds": [round((source_delta-err)/(received_delta+err), 8),
                                                round((source_delta+err)/(received_delta-err), 8)]}


def compare(source_hand, central, inbound, outbound, base, source, home, witnesses):
    delivered = mark_delivery(base+source, source_hand["marks"], inbound)
    matches = list(delivered.values())
    require(all(r == next_receipt(inbound, s) for s, r in matches),
            "Tagged snapshot copy differs from direct-link timing")
    require(len(matches) >= 3, "Too few recurrent marks for a period test")
    source_phase = source_hand["phase"]
    central_ratio = matched_ratio(source_phase, central[0]["phase"], matches)
    changed_ratio = matched_ratio(source_phase, central[1]["phase"], matches)
    intervals = []
    for a, b in zip(matches, matches[1:]):
        require(b[1] > a[1], "Marks merged at one appointment")
        intervals.append({"source_and_receiving_stage_differences": [b[0]-a[0], b[1]-a[1]],
                          **matched_ratio(source_phase, central[0]["phase"], (a, b))})

    # A named central challenge is launched on each local hand turn. A source
    # that actually reads it attaches the acknowledgment to that snapshot.
    echoes = []
    for launch in central[0]["marks"]:
        source_read = next_receipt(outbound, launch)
        returned = next_receipt(inbound, source_read) if source_read is not None else None
        if returned is not None:
            echoes.append({"launch": launch, "source_read": source_read, "central_return": returned,
                          "elapsed_stages": returned-launch,
                          "elapsed_central_hand_pulse_units": round(float((central[0]["phase"][returned]-central[0]["phase"][launch])/(GAP*UNIT)), 7)})
    identity_rows = []
    for (owner, number), (emitted, received) in delivered.items():
        witness, sharp = witnesses[received]
        identity_rows.append({"crest_id": f"{owner}/{number}", "turn_number": number,
                              "source_native_address": str(owner), "receiving_native_address": str(base+home),
                              "emission_version": emitted, "receiving_version": received,
                              "cited_source_snapshot_version": received-1,
                              "accompanying_native_origin_address": str(base+witness), "accompanying_native_sharp_read": sharp,
                              "source_hand_radians_since_local_reference": round(float(source_phase[emitted]-source_phase[0]), 8),
                              "receiver_hand_radians_since_local_reference": round(float(central[0]["phase"][received]-central[0]["phase"][0]), 8),
                              "receiver_double_duty_radians_since_local_reference": round(float(central[1]["phase"][received]-central[1]["phase"][0]), 8)})
    return {"identities": identity_rows,
            "central_hand_one_pulse_per_productive_commit": central_ratio,
            "same_matched_marks_two_pulses_per_central_commit": changed_ratio,
            "adjacent_periods_on_one_pulse_hands": intervals, "central_challenges": echoes}


def run(material):
    report_path = RUNS / "level202-r3000/level202-central.json"
    native, keys, versions, values = slice_journal(report_path)
    base = int(native["key_offset_base"])
    home = int(native["observer_native_address"]) - base
    observed = {int(keys[i]): (int(versions[i]), *divmod(int(values[i]), 4))
                for i in np.flatnonzero(versions <= STOP)}
    material_row = level202_rows(material, native)
    def row(key):
        return material_row(np.uint64(key))
    enrolled = enrolled_graph(row)
    beacons = sorted(enrolled(home).items())
    require(len(beacons) == 3, "The three preselected gateways are not enrolled")
    source_keys = [source for _, source in beacons]
    all_keys = [home, *source_keys]
    snapshots = {key: local_readings(key, row, enrolled) for key in all_keys}
    require(snapshots[home] == observed, "Central reconstruction differs in version, ingress or value")

    bookings = []
    for key in all_keys:
        peers, raw = row(key)
        active = int(raw[22]) == 1
        booking = {"key_offset": key, "opportunity_status": int(raw[22]), "booked": active,
                   "received_terminal_copies_by_slot": list(map(int, raw[37:40]))}
        if active:
            booking.update(booked_peer_offset=peers[int(raw[23])], clock_bits=int(raw[33]),
                           raw_exposure=int(raw[40])+256*int(raw[41]), corrected_exposure=int(raw[42])+256*int(raw[43]))
        bookings.append(booking)

    rng = np.random.default_rng(SEED)
    central = [hand(rng, 1), hand(rng, 2)]
    clock_panels = [{"key_offset": home, "pulses_per_commit": h["duty"], "clicks": h["clicks"]} for h in central]
    results = []
    for slot, source in beacons:
        source_hand = hand(rng, 1)
        clock_panels.append({"key_offset": source, "pulses_per_commit": 1, "clicks": source_hand["clicks"]})
        reverse = row(source)[0].index(home)
        inbound, facts_in = transfers(snapshots[home], snapshots[source], slot)
        outbound, facts_out = transfers(snapshots[source], snapshots[home], reverse)
        witnesses = {}
        for tag, (stage, ingress, value) in sorted(observed.items()):
            if ingress == slot:
                witnesses.setdefault(stage, (tag, value))
        results.append({"central_native_slot": slot, "source_key_offset": source, "source_native_slot": reverse,
                        "confirmed_facts_source_to_center": facts_in, "confirmed_facts_center_to_source": facts_out,
                        "productive_contact_versions_at_center": inbound, "productive_contact_versions_at_source": outbound,
                        **compare(source_hand, central, inbound, outbound, base, source, home, witnesses)})
    return {"source": "Reciprocal Seam v3 Level 202 radius-3000 certified core",
            "receiver_address": native["observer_native_address"], "receiver_key_offset": home,
            "archive": {"journal_sha256": native["journal_file_sha256"], "strictly_distinct_origins_whole_journal": len(keys),
                        "origin_with_a_second_report": 0, "central_receipts_through_test_window": len(observed),
                        "four_stations_native_bookings": bookings,
                        "material_sha256": {f: native["inputs_sha256"][f] for f in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")}},
            "passive_instrument": {"last_tested_version": STOP, "preselected_primary_slot": 0,
                                   "seed": SEED, "independent_copies_per_quadrature": COPIES,
                                   "simultaneous_99_percent_per_phase_error_radians": PHASE_ERROR,
                                   "two_sample_error_pulse_units_one_pulse_hand": 2*PHASE_ERROR/(GAP*UNIT),
                                   "ordered_click_columns": ["cosine", "sine"], "clock_panels": clock_panels},
            "direct_seams": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = run(args.material)
    if args.verify:
        require(receipt == json.loads((HERE / "results.json").read_text()), "Replay differs")
    else:
        print(json.dumps(receipt, indent=2))
