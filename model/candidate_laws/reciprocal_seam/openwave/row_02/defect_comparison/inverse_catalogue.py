"""Infer possible source footprints from observed deliveries on a registered native launch."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .catalogue import CATALOGUE_SHA, FAMILIES, catalogue_inputs, fetch_checked, seam_columns, sha256
from .formation_work import require
from .level13 import IDENTITY, LARGE, read_shard
from .level202 import CERTIFICATE, MATERIAL


HERE = Path(__file__).resolve().parent
RESULT = HERE/"inverse-catalogue.json"


def linked_receipts(cache, board):
    catalogue = fetch_checked(cache/"catalogue.json", FAMILIES+"catalogue.json", CATALOGUE_SHA)
    name = board+"-receipts.csv.gz"
    spec = json.loads(catalogue.read_bytes())["files"][name]
    return fetch_checked(cache/name, spec["url"], spec["sha256"])


def query(cache, board, offset, sign=None):
    """Query one native station in the complete-footprint third-delivery join."""
    if offset < 0:
        raise ValueError("Native station offsets are nonnegative")
    events = []
    with gzip.open(linked_receipts(cache, board), "rt", newline="") as f:
        for row in csv.DictReader(f):
            if int(row["receiver_offset"]) != offset:
                continue
            corrected = "upper" if int(row["corrected_active"]) else "lower"
            if sign is not None and (row["active_axis"] != "Z" or corrected != sign):
                continue
            events.append({"component_id": int(row["component_id"]), "source_offset": int(row["source_offset"]),
                           "original_partner_offset": int(row["partner_offset"]),
                           "receiver_slot": int(row["receiver_slot"]), "incoming_byte": int(row["incoming_byte"]),
                           "corroborated_sender_axis": row["active_axis"],
                           "weak_Z_sign": corrected if row["active_axis"] == "Z" else None})
    return {"board": board, "receiver_offset": offset, "requested_weak_Z_sign": sign,
            "participating_component_ids": sorted({r["component_id"] for r in events}),
            "matched_archived_deliveries": events}


def material(cache, board, hashes):
    if board == "l13":
        identity = json.loads(IDENTITY.read_bytes())
        manifest = fetch_checked(cache/"manifest.json", LARGE+"manifest.json", identity["archived_manifest_sha256"])
        entry = json.loads(manifest.read_bytes())["shards"][0]
        path = fetch_checked(cache/Path(entry["path"]).name, LARGE+entry["path"], entry["sha256"])
        hashes.update({path.name: entry["sha256"], manifest.name: sha256(manifest)})
        graph, rows = read_shard(path, entry)
        return graph, rows, np.arange(len(rows), dtype=np.uint64)
    cert = json.loads(CERTIFICATE.read_bytes())
    n = cert["buffered_owners"]
    arrays = {}
    for name, dtype, shape in (("neighbors.u32", "<u4", (n,3)), ("rows.u8", "u1", (n,48)),
                               ("keys.u64", "<u8", (n,))):
        hashes[name] = cert["inputs_sha256"][name]
        path = fetch_checked(cache/name, MATERIAL+name, hashes[name])
        arrays[name] = np.memmap(path, mode="r", dtype=dtype, shape=shape)
    return arrays["neighbors.u32"], arrays["rows.u8"], arrays["keys.u64"]


def infer_components(seams, source_key, source_slot, partner_key):
    """Build marked-face connectivity with the supplied component IDs withheld."""
    n = len(seams)
    faces, indices = np.unique(np.r_[seams["left_face_id"], seams["right_face_id"]], return_inverse=True)
    u, v = indices[:n], indices[n:]
    adjacency = coo_matrix((np.ones(n, dtype=np.int8), (u,v)), shape=(len(faces),len(faces))).tocsr()
    ncomponents, label = connected_components(adjacency, directed=False)
    require(label[u] == label[v], "Disconnected marked faces")
    darts = 3*seams["first_offset"]+seams["first_slot"]
    minimum = np.full(ncomponents, np.iinfo(np.int64).max, dtype=np.int64)
    np.minimum.at(minimum, label[u], darts)
    order = np.argsort(darts)
    prediction = 3*source_key.astype(np.int64)+source_slot
    found = np.searchsorted(darts[order], prediction)
    require((found < n).all() and np.array_equal(darts[order][found], prediction),
            "Original strict mark is absent from the complete catalogue")
    seam = order[found]
    require(seams["second_offset"][seam].astype(np.uint64) == partner_key, "Inferred partner differs from mark")
    return minimum[label[u[seam]]], ncomponents


def read_shape_index(board, wanted):
    index = HERE/"signed-shape-index.csv.gz"
    require(sha256(index) == json.loads((HERE/"signed-shapes.json").read_text())["index_sha256"],
            "Changed shape definitions")
    result = {}
    with gzip.open(index, "rt", newline="") as f:
        for r in csv.DictReader(f):
            if r["board"] == board and (k := int(r["component_id"])) in wanted:
                result[k] = int(r["signed_shape_class_id"])
    require(wanted == result.keys(), "Missing canonical shape class")
    return result


def inverse_menu(events, columns, name):
    """For each observation count compatible distinct footprint IDs in this finite catalogue."""
    buckets = defaultdict(list)
    for event in events:
        buckets[tuple(event[c] for c in columns)].append(event)
    sizes, class_sizes = Counter(), Counter()
    unique = 0
    summary = []
    for value, group in sorted(buckets.items()):
        possible = {r["component_id"] for r in group}
        classes = {r["signed_shape_class_id"] for r in group}
        sizes[len(possible)] += 1
        class_sizes[len(classes)] += 1
        unique += len(group) if len(possible) == 1 else 0
        if len(buckets) <= 20:
            summary.append({"observed": list(value), "receipts": len(group), "compatible_footprint_ids": len(possible),
                            "compatible_signed_shape_classes": len(classes)})
    out = {"menu": name, "fields": list(columns), "distinct_outcomes": len(buckets),
           "offered_receipts": len(events), "receipts_uniquely_identifying_a_footprint": unique,
           "distinct_outcomes_by_compatible_footprints": dict(sorted(sizes.items())),
           "distinct_outcomes_by_compatible_classes": dict(sorted(class_sizes.items()))}
    if summary:
        out["outcomes"] = summary
    return out


def audit(cache, board):
    _, seam_file, hashes = catalogue_inputs(cache, board)
    path = linked_receipts(cache, board)
    hashes[path.name] = sha256(path)
    with gzip.open(path, "rt", newline="") as f:
        published = list(csv.DictReader(f))
    graph, rows, keys = material(cache, board, hashes)
    # The only event input for recovering the source and original seam is the
    # receiver station. Read its incoming port and payload directly from its seal.
    receiver_key = np.array([int(r["receiver_offset"]) for r in published], dtype=np.uint64)
    receiver = np.searchsorted(keys, receiver_key)
    require((receiver < len(keys)).all() and np.array_equal(keys[receiver], receiver_key), "Missing native receiver")
    inbox = rows[receiver, 37:40]
    received = (inbox >= 16) & (inbox <= 19)
    require(received.sum(axis=1) == 1, "Receiver has multiple or absent formed-stock payloads")
    slot = np.argmax(received, axis=1)
    byte = inbox[np.arange(len(slot)),slot]
    source = graph[receiver,slot]
    require(graph[source,rows[source,23]] == receiver, "Emitter and recipient disagree on the delivery")
    require((rows[source,22] == 1) & (rows[source,2] == 2), "Sender lacks a booked formation")
    original_slot = rows[source,3]
    partner = graph[source,original_slot]
    require((keys[source] < keys[partner]) & (partner != receiver), "Formation or third receiver differs")
    back = graph[partner] == source[:,None]
    require(back.sum(axis=1) == 1, "Original partner lacks a corroborating port")
    first, second = rows[source,4+original_slot], rows[partner,4+back.argmax(axis=1)]
    require(((first == 18) & (second == 24)) | ((first == 24) & (second == 18)), "Uncorroborated strict write")
    require(byte == 16+2*(rows[source,35]&1)+(rows[source,36]&1), "Corrected and raw bits differ")
    require(rows[partner,46] == (rows[source,35]>>1)+2*(rows[source,36]>>1), "Original partner bits differ")
    axes = np.array(["X","Y","Z"])[rows[source,34]%4]  # Corroborating sender setting, absent from incoming byte.
    component, ncomponents = infer_components(seam_columns(seam_file), keys[source], original_slot, keys[partner])
    inferred = {"source_offset": keys[source], "partner_offset": keys[partner], "component_id": component,
                "receiver_slot": slot, "incoming_byte": byte}
    for field, values in inferred.items():
        require(np.array_equal(values, np.array([int(r[field]) for r in published])), "Held-out field differs: "+field)
    require(np.array_equal(axes, np.asarray([r["active_axis"] for r in published])), "Emitter axis differs")
    classes = read_shape_index(board, set(map(int, component)))
    events = []
    seals = rows[receiver]
    for i, cid in enumerate(map(int, component)):
        events.append({"component_id": cid, "signed_shape_class_id": classes[cid], "receiver_offset": int(receiver_key[i]),
                       "receiver_slot": int(slot[i]), "incoming_byte": int(byte[i]), "corrected_bit": int(byte[i])%2,
                       "sender_axis": str(axes[i]), "anonymous_material_seal": seals[i].tobytes().hex(),
                       "source_offset": int(keys[source[i]]),
                       "original_partner_offset": int(keys[partner[i]])})
    z = [r for r in events if r["sender_axis"] == "Z"]
    menus = {"all_formed_third_deliveries": [inverse_menu(events, c, name) for name, c in (
                 ("address_blind_copy", ["incoming_byte"]),
                 ("address_blind_port_and_copy", ["receiver_slot","incoming_byte"]),
                 ("address_blind_material_seal", ["anonymous_material_seal"]),
                 ("station_address_only", ["receiver_offset"]))],
             "sender_verified_Z_only": [inverse_menu(z, c, name) for name, c in (
                 ("weak_Z_sign", ["corrected_bit"]), ("address_blind_copy", ["incoming_byte"]),
                 ("address_blind_port_and_copy", ["receiver_slot","incoming_byte"]),
                 ("address_blind_material_seal", ["anonymous_material_seal"]),
                 ("station_address_only", ["receiver_offset"]),
                 ("station_and_weak_Z_sign", ["receiver_offset","corrected_bit"]),
                 ("station_port_and_weak_Z_sign", ["receiver_offset","receiver_slot","corrected_bit"]),
                 ("station_and_native_port_copy", ["receiver_offset","receiver_slot","incoming_byte"]))]}
    witnesses = defaultdict(dict)
    for r in z:
        witnesses[r["receiver_slot"],r["incoming_byte"]].setdefault(r["signed_shape_class_id"], r)
    key = max(sorted(witnesses), key=lambda k: len(witnesses[k]))
    witnessed = list(witnesses[key].values())
    require(len(witnessed) >= 2, "Degeneracy control lacks two distinct signed shapes")
    return {"inputs_sha256": hashes, "released_complete_footprints": ncomponents,
            "third_receiver_events": len(events), "verified_Z_events": len(z),
            "distinct_footprints_with_third_events": len(set(map(int, component))),
            "event_source_and_partner_and_component_recovered": len(events),
            "menus": menus, "same_unaddressed_Z_port_and_copy_different_footprints":
                [{k: v for k, v in e.items() if k != "anonymous_material_seal"} for e in witnessed[:2]],
            "classes_exhibiting_this_same_port_and_copy": len(witnessed)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--l13-cache", type=Path)
    parser.add_argument("--l202-cache", type=Path)
    parser.add_argument("--board", choices=("l13","l202"))
    parser.add_argument("--receiver-offset", type=int)
    parser.add_argument("--z-sign", choices=("lower","upper"))
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    caches = {"l13": args.l13_cache, "l202": args.l202_cache}
    if args.board is not None or args.receiver_offset is not None or args.z_sign is not None:
        if args.board is None or args.receiver_offset is None or caches[args.board] is None or args.verify:
            parser.error("A lookup needs --board, --receiver-offset and that board's cache")
        print(json.dumps(query(caches[args.board], args.board, args.receiver_offset, args.z_sign), indent=2))
    else:
        if any(c is None for c in caches.values()):
            parser.error("The two-board audit needs --l13-cache and --l202-cache")
        output = {"boards": {board: audit(cache, board) for board, cache in caches.items()},
                  "scope": "Supports of archived third-receiver outcomes within these launches and complete catalogues. "
                           "An address-conditioned singleton is a one-launch identification. The port and two bits "
                           "are available at the recipient. The weak axis is a sender setting. Finding the original "
                           "marked component requires the corroborating sender, partner and shared face map."}
        serial = json.dumps(output, indent=2, allow_nan=False)+"\n"
        if args.verify:
            if serial != RESULT.read_text():
                raise ValueError("Inverse catalogue differs from its deposited reading")
            print("Verified both finite inverse menus and the blind source-to-footprint reconstruction.")
        else:
            RESULT.write_text(serial)
            print({k: b["event_source_and_partner_and_component_recovered"] for k,b in output["boards"].items()})
