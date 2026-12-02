"""Match the central Level 202 beacon records to transverse rulers on each echo shell."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import pi
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.clocked_waist_ambiguity import (
    STOP, closed_paths, inventory, relay, transcript_digest,
)
from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import (
    RUNS, central_reads, enrolled_graph, level202_rows, require,
)


HERE = Path(__file__).resolve().parent
EXPECTED_STAR = (1597151106, 1597151119, 1597151113)


def booked_link(owner, row):
    peers, source = row(owner)
    if source[22] != 1:
        return None
    peer = peers[int(source[23])]
    opposite_peers, receiver = row(peer)
    copied = int(receiver[37 + opposite_peers.index(owner)])
    held_stock = source[2] == 1
    prefix = 8 if held_stock else 16
    column = 31 if held_stock else 35
    expected = prefix | (int(source[column] & 1) << 1) | int(source[column + 1] & 1)
    require(copied == expected, "Booked peer lacks paired raw and corrected detector outcomes")
    trial = int(source[29])
    if trial == 0:
        pulses = 0
    elif trial <= 24:
        pulses = 1 if trial % 2 else 11
    else:
        pulses = 2
    raw, corrected = [int(source[i]) + 256*int(source[i+1]) for i in (40, 42)]
    residual = 2*raw - corrected - pulses
    require(residual == 12, "Clock exposure differs from the two registered swaps")
    return {"source": owner, "receiver": peer, "receiving_copy": copied,
            "click_pattern": int(source[33]),
            "source_return_bits_raw_corrected": [int(source[column] & 1), int(source[column+1] & 1)],
            "raw_exposure": raw, "corrected_exposure": corrected, "trial_pulses": pulses,
            "remaining_swap_exposure": residual}


def shell_area_control():
    """Grant perfect angular bearings and identical stationary proper-clock ratios."""
    fraction = Fraction(1, 32)
    q_squared = 1 - fraction**2
    records = []
    for R in (Fraction(2), Fraction(4)):
        shell = 4 * (R*fraction)**2  # Areas divided by pi.
        horizon = 4 * R**2
        require(shell / (1 - q_squared) == horizon, "Static-shell inversion failed")
        records.append({"hypothetical_horizon_radius": str(R), "shell_area_over_pi": str(shell),
                        "horizon_area_over_pi": str(horizon)})
    # An independent transverse proper arc length L on a verified round shell plus its
    # central angular separation theta breaks the scale freedom: L=r*theta.
    angle = pi/2
    transverse = [float(Fraction(x["hypothetical_horizon_radius"]) * fraction)*angle for x in records]
    return {"common_beacon_squared_lapse": str(q_squared), "common_angular_aperture": "pi/2",
            "assigned_static_shells": records, "distinct_transverse_proper_arcs": transverse,
            "shell_area_factor_at_equal_lapse_and_bearings": 4}


def audit(material):
    directory = RUNS / "level202-r3000"
    receipt = json.loads((directory / "level202-central.json").read_text())
    home = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    archived = central_reads(directory / receipt["journal"], receipt, max_version=64)
    reader = level202_rows(material, receipt)

    def row(owner):
        return reader(np.uint64(owner))

    neighbors = enrolled_graph(row)
    star = tuple(neighbors(home)[s] for s in (0, 1, 2))
    require(star == EXPECTED_STAR, "Different central beacon enrollment")
    domain = inventory(home, neighbors)
    readings, successors, events, _ = relay(home, domain, row, neighbors, lambda a, b: 0)
    require(readings == {i: x for i, x in archived.items() if x[0] <= STOP},
            "Locally reconstructed journal differs from archive")
    timed, pairs = closed_paths(home, successors)
    duration = {i: t for i, t in timed if t is not None}
    require({i for i, t in duration.items() if t == 2} == set(star), "Wrong nearest echo shell")
    clock_links = [link for owner in duration if (link := booked_link(owner, row)) is not None]
    shell_surveys = []
    for t in sorted(set(duration.values())):
        same = sorted(i for i, d in duration.items() if d == t)
        sides = [link for link in clock_links if link["source"] in same and link["receiver"] in same]
        joins = {tuple(sorted((link["source"], link["receiver"]))) for link in sides}
        triangle_count = sum(all(edge in joins for edge in combinations(triple, 2))
                             for triple in combinations(same, 3))
        shell_surveys.append({"return_version": t, "responders": len(same),
                              "responder_offsets": same,
                              "distinct_central_ingress_slots": sorted({readings[i][1] for i in same}),
                              "terminal_clock_links_between_responders": sides,
                              "triangles_with_three_clocked_sides": triangle_count})

    star_receipts = []
    for slot, i in enumerate(star):
        order, ingress, load = archived[i]
        require((order, ingress) == (1, slot), "Origin lacks its expected shared receipt")
        peers, material_row = row(i)
        reciprocal_slot = peers.index(home)
        root_row = row(home)[1]
        own_comparison = int(root_row[4 + slot])
        other_comparison = int(material_row[4 + reciprocal_slot])
        require((own_comparison & 3) == ((other_comparison >> 2) & 3)
                and ((own_comparison >> 2) & 3) == (other_comparison & 3),
                "Central and beacon sharp-load comparisons disagree")
        star_receipts.append({"source_offset": i, "central_slot": slot, "first_archived_version": order,
                              "central_journal_port_and_load": 4*slot + load,
                              "beacon_reciprocal_slot": reciprocal_slot,
                              "central_and_beacon_primary_comparison_bytes": [own_comparison, other_comparison],
                              "shared_load": load, "central_return_version": duration[i],
                              "terminal_booking_by_source": booked_link(i, row)})
    earlier = json.loads((HERE.parent / "clocked-waist-ambiguity.json").read_text())
    digest = transcript_digest(readings, timed, pairs)
    require(all(digest == x["joint_observation_sha256"] for x in earlier["curvature_models"]),
            "Named returns differ from the two static-model witnesses")
    return {"schema": "reciprocal-seam-v3.named-beacon-shell-area.v1",
            "receiver_native_address": receipt["observer_native_address"], "receiver_offset": home,
            "journal_sha256": receipt["journal_file_sha256"],
            "material_sha256": {p: receipt["inputs_sha256"][p] for p in (
                "rows.u8", "keys.u64", "neighbors.u32", "core-mask.u8")},
            "archived_first_receipts_through_64": len(archived),
            "echo_causal_tip": STOP, "events_in_tip_past": events,
            "matched_echo_transcript_sha256": digest,
            "preselected_beacon": star_receipts[0], "all_central_neighbours": star_receipts,
            "all_booked_sources_among_returning_reflectors": clock_links,
            "nearest_shell_three_leg_returns": [
                {"reflectors": [i, j], "forward": forward, "reverse": reverse}
                for d, i, j, forward, reverse in pairs if d == 2],
            "all_echo_shells": shell_surveys, "all_responding_beacon_count": len(duration),
            "booked_sources_among_responders": len(clock_links),
            "shells_with_closed_clock_triangle": sum(s["triangles_with_three_clocked_sides"] > 0
                                                       for s in shell_surveys),
            "terminal_clock_statuses_for_responders": dict(sorted(Counter(
                int(row(i)[1][22]) for i in duration).items())),
            "static_shell_area_control": shell_area_control(),
            "typed_observations": {
                "added_tag_return_time": {"units": "central productive comparison intervals", "value": duration[star[0]]},
                "independent_proper_shell_area": {
                    "status": "unidentified_on_tested_instruments", "value": None,
                    "reason": "All same-shell pairs lack a booked transverse clock link. Central ingress reports a slot. No calibrated transverse proper area is reported."},
                "ingoing_null_areal_drift": {
                    "status": "unidentified_on_tested_instruments", "value": None,
                    "reason": "The same freely propagating ingoing front has no pair of independently measured proper areal radii at separated times."}}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    measured = json.dumps(audit(args.material), indent=2) + "\n"
    if args.verify:
        require(measured == (HERE / "results.json").read_text(), "Registered beacon area audit differs")
    else:
        print(measured, end="")
