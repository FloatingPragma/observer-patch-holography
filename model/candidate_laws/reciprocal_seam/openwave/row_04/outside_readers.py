"""Compare four outside observers' subsequent primary receipts after two different launches."""

import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "v3" / "runs"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def open_records(folder, receipt):
    bounded = "buffered_owners" in receipt
    count = receipt.get("buffered_owners", receipt["reporting_owners"])
    if bounded:
        pins = receipt["inputs_sha256"]
    else:
        source = receipt["native_input_provenance"]
        pins = {**source["geometry_sha256"], "rows.u8": source["rows_sha256"]}
    schemas = {"rows.u8": ("u1", (count, 48)), "neighbors.u32": ("<u4", (count, 3)),
               "reverse.u8": ("u1", (count, 3))}
    if bounded:
        schemas["core-mask.u8"] = ("u1", (count,))
    arrays = {}
    for name, (dtype, shape) in schemas.items():
        with (folder / name).open("rb") as stream:
            check(file_digest(stream, "sha256").hexdigest() == pins[name], name + " digest mismatch")
        arrays[name] = np.memmap(folder / name, dtype=dtype, shape=shape, mode="r")
    return arrays, {name: pins[name] for name in schemas}


def depth(rows, owners):
    return rows[owners, 8:14].copy().view("<u2")


def external_contacts(owners, root_slots, rows, graph, reverse):
    # Each station has three slots. Keep the two outside the launch seam.
    slots = (root_slots[:, None] + np.array([1, 2])) % 3
    peers = graph[owners[:, None], slots]
    back = reverse[owners[:, None], slots]
    return slots, peers, back


def signature(owners, slots, peers, back, rows, graph):
    endpoint = rows[owners[:, None], 4 + slots]
    third = rows[peers, 4 + back]
    check(np.all(graph[peers, back] == owners[:, None]), "Outside contact is not reciprocal")
    check(np.all((endpoint >> 4) == 0) and np.all((endpoint & 3) == 1),
          "Later endpoint read was not a quiet one-unit reading")
    check(np.all(third == (4 + ((endpoint >> 2) & 3))), "Outside copy disagrees")
    check(np.all((third & 3) <= 2), "Invalid outside load")
    order = np.take_along_axis(depth(rows, owners), slots, axis=1)
    check(np.all(order[:, 0] != order[:, 1]), "Simultaneous contacts on an endpoint")
    outside_depth = rows[peers, 8 + 2*back].astype(np.uint32) + 256*rows[peers, 9 + 2*back].astype(np.uint32)
    check(np.all(order == outside_depth), "Outside clock order disagrees")
    # Sorted integers encode (absolute booking depth, endpoint slot, outside slot, outside reading).
    return np.sort(((order.astype(np.uint32)*3 + slots)*3 + back)*3 + (third & 3), axis=1)


def scan(folder, receipt):
    arrays, pins = open_records(folder, receipt)
    rows, graph, reverse = (arrays[name] for name in ("rows.u8", "neighbors.u32", "reverse.u8"))
    mask = arrays.get("core-mask.u8")
    counts, first = [Counter(), Counter()], [{}, {}]
    for start in range(0, len(rows), 1 << 17):
        stop = min(start + (1 << 17), len(rows))
        owner_block = np.arange(start, stop)
        for slot in range(3):
            tag = rows[start:stop, 4 + slot]
            peer_block = graph[start:stop, slot]
            eligible = ((tag == 5) | (tag == 18) | (tag == 24)) & (owner_block < peer_block) & (peer_block < len(rows))
            if mask is not None:
                eligible &= mask[start:stop] != 0
            left = owner_block[eligible]
            right = peer_block[eligible]
            if mask is not None:
                in_core = mask[right] != 0
                left, right = left[in_core], right[in_core]
            back = reverse[left, slot]
            left_times, right_times = depth(rows, left), depth(rows, right)
            birth = left_times[:, slot]
            first_at_both = ((birth > 0) & (birth < 65535) &
                             (birth == right_times[np.arange(len(right)), back]) &
                             ((left_times > birth[:, None]).sum(axis=1) == 2) &
                             ((right_times > birth[:, None]).sum(axis=1) == 2) &
                             (left_times.max(axis=1) < 65535) & (right_times.max(axis=1) < 65535))
            left, right, back = left[first_at_both], right[first_at_both], back[first_at_both]
            launch = rows[left, 4+slot]
            other = rows[right, 4+back]
            check(np.all(graph[right, back] == left) and
                  np.all(other == ((launch & 0xf0) | ((launch & 3) << 2) | ((launch >> 2) & 3))),
                  "Two launch peers disagree")
            left_slots, left_peers, left_back = external_contacts(left, np.full(len(left), slot), rows, graph, reverse)
            right_slots, right_peers, right_back = external_contacts(right, back, rows, graph, reverse)
            peers = np.column_stack((left_peers, right_peers))
            usable = np.all(peers < len(rows), axis=1) & np.all(np.diff(np.sort(peers, axis=1), axis=1) != 0, axis=1)
            if mask is not None:
                usable &= np.all(mask[np.minimum(peers, len(rows)-1)] != 0, axis=1)
            if not np.any(usable):
                continue
            a = signature(left[usable], left_slots[usable], left_peers[usable], left_back[usable], rows, graph)
            b = signature(right[usable], right_slots[usable], right_peers[usable], right_back[usable], rows, graph)
            patterns = np.column_stack((birth[first_at_both][usable], a, b))
            strict = launch[usable] != 5
            for label, selection in enumerate((~strict, strict)):
                if not np.any(selection):
                    continue
                unique, indexes, sizes = np.unique(patterns[selection], return_index=True, return_counts=True, axis=0)
                homes, partners = left[usable][selection], right[usable][selection]
                for pat, index, size in zip(unique, indexes, sizes):
                    key = tuple(map(int, pat))
                    counts[label][key] += int(size)
                    first[label].setdefault(key, [int(homes[index]), int(partners[index])])
    held, formed = counts
    shared = held.keys() & formed.keys()
    check(bool(shared), "No matched pair")
    witness = max(shared, key=lambda k: (min(formed[k], held[k]), k))
    return {"level": receipt["level"], "release": receipt["release"], "seed": receipt["base_seed"],
            "population": receipt["reporting_owners"], "inputs_sha256": pins,
            "formed_pairs": sum(formed.values()), "quiet_initial_units": sum(held.values()),
            "distinct_formed_patterns": len(formed), "distinct_quiet_patterns": len(held),
            "patterns_recorded_on_both_launches": len(shared),
            "formed_pairs_matching_a_quiet_pattern": sum(formed[key] for key in shared),
            "quiet_pairs_matching_a_formed_pattern": sum(held[key] for key in shared),
            "disjoint_one_to_one_matches": sum(min(formed[key], held[key]) for key in shared),
            "example": {"launch_depth": witness[0], "later_codes": list(witness[1:]),
                        "formed_pair_row_indices": first[1][witness], "quiet_pair_row_indices": first[0][witness],
                        "formed_count": formed[witness], "quiet_count": held[witness]}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level10", type=Path)
    cli.add_argument("level202", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    levels = [(args.level10, RUNS / "level10-observer0.json"),
              (args.level202, RUNS / "level202-r3000/level202-central.json")]
    result = {"measurements": [scan(folder, json.loads(receipt.read_text())) for folder, receipt in levels]}
    if args.verify:
        check(result == json.loads((HERE / "outside-readers.json").read_text()), "Receipt mismatch")
    else:
        print(json.dumps(result, indent=2))
