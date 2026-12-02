"""Recover local arrested gradients from the sharp records of both Book endpoints."""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path
import sys
import numpy as np


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]
sys.path.insert(0, str(V3.parent / "openwave" / "row_30"))
from cross_level import check_digest, level13_rows, level202_rows, require


def contacts_at(reader, center, radius):
    def decode(row, slot):
        word = int(row[4 + slot])
        depth = int(row[8 + 2 * slot]) + 256 * int(row[9 + 2 * slot])
        return word >> 4, word & 3, (word >> 2) & 3, depth

    @cache
    def final_reading(owner):
        _, row = reader(owner)
        require(row[47] == 1, "Uncertified owner's record")
        q = int(row[0])
        offers = sorted((decode(row, slot) for slot in range(3)), key=lambda event: event[3])
        active_depths = [event[3] for event in offers if event[3] > 0]
        require(len(active_depths) == len(set(active_depths)), "Ambiguous local reading order")
        for kind, before, peer, depth in offers:
            if kind == 3:
                require(depth == 0, "Decline has enrolled depth")
                continue
            require(depth > 0 and before == q and kind in (0, 1), "Bad enrolled reading")
            strict = {before, peer} == {0, 2}
            require(strict == (kind == 1), "Wrong enrolled decision")
            if strict:
                q = 1
        require(q == row[1], "Local contact history disagrees with terminal sharp reading")
        return q

    sites = frontier = {center}
    for _ in range(radius):
        frontier = {peer for owner in frontier for peer in reader(owner)[0]} - sites
        sites = sites | frontier

    outcomes = {name: Counter() for name in ("enrolled", "declined")}
    strict = changed = 0
    via_unit = 0
    units_with_both = 0
    witnesses = {}
    for owner in sorted(sites):
        peers, row = reader(owner)
        final = final_reading(owner)
        changed += int(row[0] != final)
        stable_neighbors = {0: [], 2: []}
        for slot, other in enumerate(peers):
            if other not in sites:
                continue
            back_peers, peer_row = reader(other)
            other_slot = back_peers.index(owner)
            kind, before, peer_before, depth = decode(row, slot)
            backwards = decode(peer_row, other_slot)
            require(backwards == (kind, peer_before, before, depth), "Opposite seam copies disagree")
            enrolled = bool(int(row[7]) & (1 << slot) and int(peer_row[7]) & (1 << other_slot))
            require(enrolled == (depth > 0) == (kind != 3), "Enrollment differs from offer record")
            peer_final = final_reading(other)
            if final == 1 and peer_final in (0, 2) and enrolled:
                require(peer_before == peer_final, "Terminal extreme is absent from middle observer's record")
                stable_neighbors[peer_final].append(other)
            if owner >= other:
                continue
            pair = sorted((final, peer_final))
            counts = outcomes["enrolled" if enrolled else "declined"]
            counts[f"{pair[0]}-{pair[1]}"] += 1
            strict += int(kind == 1)
            if pair == [0, 2]:
                require(kind == 3 and {before, peer_before} == {0, 2}, "Unresolved enrolled extreme pair")
                witnesses.setdefault("opposite_declined", [owner, other])
        a, b = stable_neighbors[0], stable_neighbors[2]
        if a and b:
            units_with_both += 1
            via_unit += len(a) * len(b)
            witnesses.setdefault("two_enrolled_contacts", [a[0], owner, b[0]])
    initial = Counter(int(reader(owner)[1][0]) for owner in sites)
    final = Counter(final_reading(owner) for owner in sites)
    return {
        "center_offset": center, "native_geometry_radius": radius, "owners": len(sites),
        "initial_counts_0_1_2": [initial[q] for q in range(3)],
        "terminal_counts_0_1_2": [final[q] for q in range(3)],
        "owners_with_measured_change": changed,
        "strict_internal_seams": strict,
        "internal_seams_by_terminal_load_pair": {
            name: dict(sorted(counts.items())) for name, counts in outcomes.items()},
        "unit_owners_with_both_extremes_on_enrolled_contacts": units_with_both,
        "enrolled_zero_unit_two_paths": via_unit,
        "native_key_offset_witnesses": witnesses,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--level13-shards", type=Path, required=True)
    cli.add_argument("--level13-manifest", type=Path, required=True)
    cli.add_argument("--level202-material", type=Path, required=True)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    runs = V3 / "runs"
    r13 = json.loads((runs / "level13-observer0.json").read_text())
    r202 = json.loads((runs / "level202-r3000" / "level202-central.json").read_text())
    small, shards = level13_rows(args.level13_shards, args.level13_manifest,
                                 runs / "level13-material-identity.json")
    large_table = level202_rows(args.level202_material, r202)
    # Match the native unsigned key dtype to avoid converting the entire search table.
    def large(key):
        return large_table(np.uint64(key))

    report = {}
    for receipt, reader in [(r13, small), (r202, large)]:
        center = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
        report[str(receipt["level"])] = contacts_at(reader, center, 64)
    report["verified_level13_material_shard_sha256"] = shards
    report["verified_level202_material_sha256"] = {
        name: r202["inputs_sha256"][name] for name in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")}
    summary_path = args.level13_manifest.with_name("summary.json")
    summary_digest = r13["native_input_provenance"]["summary_sha256"]
    check_digest(summary_path, summary_digest)
    summary = json.loads(summary_path.read_text())
    strict = r13["native_primary_seams"]["strict"]
    terminal_extremes = summary["core_probe_status_counts"][2]
    owners = r13["complete_graph_census"]["owners"]
    require(owners == summary["reported_owners"] == sum(summary["core_probe_status_counts"])
            and strict == summary["strict_all_owners"], "Incomplete whole-sphere summary")
    report["whole_level13"] = {
        "verified_material_summary_sha256": summary_digest,
        "owners": owners, "strict_seams": strict, "terminal_nonunit_owners": terminal_extremes,
        "initial_nonunit_owners_inferred_from_strict_consumption": terminal_extremes + 2 * strict,
        "initial_nonunit_readings_received_by_observer0": r13["load_counts"][0] + r13["load_counts"][2],
        "observer0_component_terminal_nonunit_lower_bound": r13["load_counts"][0] + r13["load_counts"][2] - 2 * strict,
    }
    if args.verify:
        require(report == json.loads((HERE / "contacts.json").read_text()), "Different reconstruction")
    else:
        print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
