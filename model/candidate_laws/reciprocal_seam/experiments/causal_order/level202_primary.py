"""Census primary material-writer ancestry on the deposited, buffered Level 202 slice.

Run with the local buffered replay directory containing rows.u8 and its geometry
arrays, and --output FILE. Records are read in chunks. Only a strict write can
replace the initial sharp home load, and a home can undergo at most one such
write. The two recorded endpoint values therefore identify their suppliers.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


HASHES = {
    "rows.u8": "83965676b8958bf9deec4bf25e10e0f74b59e8c2f5d9e1e3e5420aeda701d5c7",
    "geometry.json": "5f313d298a9a05f35f3643f383bfd32752de3af42b6ab8f38953bee02e6bdac7",
    "neighbors.u32": "4f254b7975dac5f74d17328909de099195977008e33aabb408762b985921870c",
    "reverse.u8": "508600d0eba1e30412afbf44e813d7f894b11c6e0f7adb4e440067b320d2feb8",
    "core-mask.u8": "c08e3cdb7e9b3c366043bcfe19b991789c3e1c10e2b1151b9aac1d997b12bb05",
    "keys.u64": "807875cfdfc503b7834d8258b582cc625dd27508cc83ab737cf6022a98977df8",
    "summary.json": "548ef1849032cd0b545aab39f9eb696e2cf6ec4e2411a6e4e2ab33cab1147b3d",
}


def require(value, reason):
    if not np.all(value):
        raise ValueError(reason)


def writer(rows, depth, graph, owner, other, value, enrolled, event_depth):
    changed = enrolled & (value != rows[owner, 0])
    home = owner[changed]
    supplier_slot = rows[home, 3]
    require((rows[home, 2] == 2) & (supplier_slot < 3) & (value[changed] == 1),
            "Read has no unique strict writer of a single load")
    require((rows[home, 4+supplier_slot] >> 4 == 1)
            & (graph[home, supplier_slot] != other[changed])
            & (depth[home, supplier_slot] < event_depth[changed]),
            "Strict supplier fails receipt, distinct seam or local order check")
    return changed.astype(np.uint8)


def tally(counter, mask, decisions, changes, still_ready, event_depth):
    n = int(mask.sum())
    if not n:
        return
    d, c = decisions[mask], changes[mask]
    counter.update({
        "shared_opportunities": n,
        "quiet": int(np.sum(d == 0)), "strict": int(np.sum(d == 1)), "abstained": int(np.sum(d == 3)),
        "height_one_seams": int(np.sum(c == 0)), "height_two_seams": int(np.sum(c > 0)),
        "quiet_seams_reading_two_earlier_formations": int(np.sum(c == 2)),
        "endpoint_reads_from_strict_writers": int(c.sum()),
        "residual_double_vacancy_enrolled": int(np.sum(still_ready[mask] & (d != 3))),
        "residual_double_vacancy_abstained": int(np.sum(still_ready[mask] & (d == 3))),
    })
    counter["maximum_book_depth"] = max(counter["maximum_book_depth"], int(event_depth[mask].max()))


def run(folder):
    for name, expected in HASHES.items():
        with (folder/name).open("rb") as stream:
            require(file_digest(stream, "sha256").hexdigest() == expected, f"Wrong input: {name}")
    summary = json.loads((folder/"summary.json").read_text())
    n = summary["owners_including_halo"]
    rows = np.memmap(folder/"rows.u8", mode="r", dtype="u1", shape=(n, 48))
    depth = rows[:, 8:14].view("<u2")
    graph = np.memmap(folder/"neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    reverse = np.memmap(folder/"reverse.u8", mode="r", dtype="u1", shape=(n, 3))
    core = np.memmap(folder/"core-mask.u8", mode="r", dtype="u1", shape=(n,))
    keys = np.memmap(folder/"keys.u64", mode="r", dtype="<u8", shape=(n,))
    address_base = int(json.loads((folder/"geometry.json").read_text())["address_base"])
    sample = None
    # A home participates in at most one formation. Index each strict seam
    # by its smaller endpoint, so fan-out counting needs one byte per home.
    quiet_readers = np.zeros(n, dtype="u1")
    is_strict_source = np.zeros(n, dtype=bool)
    domains = {name: Counter() for name in ("core_core", "core_halo", "halo_halo")}
    external_stubs = core_homes = acquired_held = acquired_formed = 0
    for start in range(0, n, 100000):
        ids = np.arange(start, min(n, start+100000))
        batch = rows[start:start+len(ids)]
        in_core = core[ids] == 1
        require((core[ids] <= 1) & (~in_core | (batch[:, 47] == 1)), "Incomplete reporting dependency")
        core_homes += int(in_core.sum())
        acquired_held += int(np.sum(in_core & (batch[:, 22] == 1) & (batch[:, 2] == 1)))
        acquired_formed += int(np.sum(in_core & (batch[:, 22] == 1) & (batch[:, 2] == 2)))
        strict_by_slot = (batch[:, 4:7] >> 4) == 1
        counts = strict_by_slot.sum(axis=1)
        require((counts <= 1) & ((counts == 1) == (batch[:, 2] == 2)), "Multiple or missing strict writers")
        require(batch[:, 1] == np.where(counts == 1, 1, batch[:, 0]), "Wrong settled load")
        for slot in range(3):
            peer = graph[ids, slot]
            missing = peer == np.iinfo(np.uint32).max
            external_stubs += int(missing.sum())
            require(~in_core | ~missing, "Missing core neighbour")
            present = ~missing & (ids < peer)
            a, b = ids[present], peer[present]
            back = reverse[a, slot]
            require((b < n) & (back < 3), "Invalid retained seam")
            require((graph[b, back] == a) & (reverse[b, back] == slot), "Nonreciprocal seam")
            left, right = rows[a, 4+slot], rows[b, 4+back]
            x, y, decision = left & 3, (left >> 2) & 3, left >> 4
            enrolled = ((rows[a, 7] >> slot) & (rows[b, 7] >> back) & 1) == 1
            event_depth = depth[a, slot]
            require((x == ((right >> 2) & 3)) & (y == (right & 3)) & (x <= 2) & (y <= 2)
                    & (decision == right >> 4) & (event_depth == depth[b, back])
                    & ((event_depth > 0) == enrolled), "Endpoint records disagree")
            ready = ((x == 0) & (y == 2)) | ((x == 2) & (y == 0))
            require(decision == np.where(enrolled, ready, 3), "Incorrect decision")
            changed_a = writer(rows, depth, graph, a, b, x, enrolled, event_depth)
            changed_b = writer(rows, depth, graph, b, a, y, enrolled, event_depth)
            changes = changed_a + changed_b
            is_strict_source[a[decision == 1]] = True
            for home in (a[changed_a != 0], b[changed_b != 0]):
                source = np.minimum(home, graph[home, rows[home, 3]])
                np.add.at(quiet_readers, source, 1)
            require((decision == 0) | (changes == 0), "Non-quiet service depends on earlier material write")
            xt, yt = rows[a, 1], rows[b, 1]
            still_ready = ((xt == 0) & (yt == 2)) | ((xt == 2) & (yt == 0))
            classes = core[a] + core[b]
            for count, name in enumerate(("halo_halo", "core_halo", "core_core")):
                tally(domains[name], classes == count, decision, changes, still_ready, event_depth)
            if sample is None:
                for i in np.flatnonzero((classes == 2) & (changes == 2)):
                    ends = [int(a[i]), int(b[i])]
                    suppliers = [int(graph[u, rows[u, 3]]) for u in ends]
                    if any(not core[u] for u in suppliers):
                        continue
                    owners = ends + suppliers
                    require(len(set(owners)) == 4, "Strict supplier seams share a home")
                    sample = {
                        "owners": [{"buffer_ordinal": u, "native_decimal_address": str(address_base+int(keys[u])),
                                    "sealed_load": int(rows[u, 0]), "settled_load": int(rows[u, 1])} for u in owners],
                        "strict_parent_seams": [{"owners": [u, v], "port_slots": [int(rows[u, 3]), int(rows[v, 3])],
                                                 "book_depth": int(depth[u, rows[u, 3]])}
                                                for u, v in zip(ends, suppliers)],
                        "quiet_comparison": {"owners": ends, "port_slots": [slot, int(back[i])],
                                             "read_loads": [int(x[i]), int(y[i])], "book_depth": int(event_depth[i])},
                    }
                    break

    def combined(names):
        total = {field: sum(domains[k][field] for k in names) for field in domains["core_core"]}
        total["maximum_book_depth"] = max(domains[k]["maximum_book_depth"] for k in names)
        return total

    buffered = combined(domains)
    incident = combined(("core_core", "core_halo"))
    require(core_homes == summary["reported_owners"], "Incorrect reporting population")
    for key in ("quiet", "strict", "abstained"):
        require(buffered[key] == summary[f"{key}_all_owners"], "Native census disagrees")
    require(buffered["residual_double_vacancy_enrolled"] == 0, "An unchanged enrolled batch has a residual strict input")
    require(sample is not None, "No reporting witness found")
    gates = buffered["shared_opportunities"]
    changed = buffered["endpoint_reads_from_strict_writers"]
    require((quiet_readers <= 4) & (is_strict_source | (quiet_readers == 0)), "Unexpected strict-source branching")
    fan_counts = np.bincount(quiet_readers[is_strict_source], minlength=5)
    require(fan_counts.sum() == buffered["strict"] and fan_counts @ np.arange(5) == changed, "Inconsistent reader count")
    return {
        "release": "20261201-coupled-v2", "level": 202, "seed": summary["seed"], "input_sha256": HASHES,
        "reporting_owners": core_homes, "buffered_owners": n, "omitted_exterior_stubs": external_stubs,
        "scope": "The buffered finite execution includes its retained halo. Target seams incident on the reporting core have certified exterior-independent records. Core–halo target events can cite a halo preparation or strict seam. The core-incident table counts target seams, without deleting those supplying parents. Halo-only observations describe the buffered replay.",
        "relation": "Each recorded opportunity consumes the two sealed enrollment versions. Each mutually enrolled seam also reads both reconstructed sharp home values. A changed load has exactly one strict writer, jointly retained at a distinct incident seam earlier in local order. A strict writer consumes two preparation loads and leaves two singles, so a later strict writer cannot consume either output. Quiet comparisons retain material. Book precedence is reported separately.",
        "by_endpoint_membership": domains, "all_buffered": buffered, "incident_on_core": incident,
        "reporting_witness": sample,
        "full_buffered_primary_order": {
            "events": n+gates, "height_zero_preparations": n, "height_one": buffered["height_one_seams"],
            "height_two": buffered["height_two_seams"], "maximum_material_enrollment_height": 2 if changed else 1,
            "direct_writer_edges": 2*gates+changed, "hasse_covers": 2*gates,
            "strict_ordered_pairs": 2*gates+2*changed,
            "whole_order_comparable_fraction": (2*gates+2*changed)/((n+gates)*(n+gates-1)//2),
            "strict_seams_by_number_of_later_quiet_readers": {str(i): int(x) for i, x in enumerate(fan_counts)},
            "intervals_with_one_interior_event": 2*changed, "maximum_closed_interval_events": 3 if changed else 2,
            "count_proof": "Each seam receives both endpoint preparations, directly or through its material writer. Each read from an earlier strict seam adds that writer and its other endpoint's preparation to ancestry. Distinct strict seams have disjoint owners; the other endpoint is outside the target seam. Thus each such read adds two comparable pairs and two three-event intervals.",
        },
        "terminal_core": {"acquired_held_stock": acquired_held, "acquired_formed_stock": acquired_formed,
                          "scope": "These booked comparisons follow primary settlement. The formed half is read against its original partner; no terminal output is consumed by a later terminal probe in this release."},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("buffered_replay", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    receipt = run(args.buffered_replay)
    args.output.write_text(json.dumps(receipt, indent=2)+"\n")
