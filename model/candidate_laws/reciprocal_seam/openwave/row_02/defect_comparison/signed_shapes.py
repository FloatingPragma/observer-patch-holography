"""Classify the published marked-face components by signed graph isomorphism."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import io
from itertools import combinations, permutations
import json
from math import log
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np

from .catalogue import catalogue_inputs, seam_columns, sha256


HERE = Path(__file__).resolve().parent
JOIN = "signed-shape-index.csv.gz"
RESULT = "signed-shapes.json"
BOARDS = ("l13", "l202")


def signature(curls, edges):
    """Canonical colored graph up to relabeling and one global reversal of all curls."""
    neighbors = {face: [] for face in curls}
    for a, b in edges:
        if a == b:
            raise ValueError("A marked surface seam borders one face twice")
        neighbors[a].append(b)
        neighbors[b].append(a)
    pending, connected = [next(iter(curls))], set()
    while pending:
        a = pending.pop()
        if a not in connected:
            connected.add(a)
            pending.extend(neighbors[a])
    if connected != set(curls):
        raise ValueError("A catalogue component is disconnected")

    if len(edges) == len(curls)-1:
        # Strip all tips at once to leave the central face or pair of central faces.
        remaining = set(curls)
        while len(remaining) > 2:
            tips = {v for v in remaining if sum(w in remaining for w in neighbors[v]) == 1}
            remaining -= tips
        def encode(v, parent, sign):
            return sign*curls[v], tuple(sorted(encode(w, v, sign) for w in neighbors[v] if w != parent))
        return "tree", min(encode(root, None, sign) for root in remaining for sign in (-1, 1))

    # General small controls may contain cycles. Record each color and every
    # edge multiplicity, including zeros. Lexicographic minimization is exact.
    if len(curls) > 8:
        raise ValueError("Non-tree component exceeds the eight-face exhaustive domain")
    multiplicity = Counter(tuple(sorted(edge)) for edge in edges)
    def linear(order, sign):
        return (tuple(sign*curls[v] for v in order),
                tuple(multiplicity[tuple(sorted(edge))] for edge in combinations(order, 2)))
    return "graph", min(linear(order, sign) for order in permutations(curls) for sign in (-1, 1))


def controls():
    for curls, edges in [
        ({1: 1, 2: -2, 3: 0, 4: 1}, [(1, 2), (2, 3), (3, 4)]),
        ({1: 0, 2: 0, 3: 0, 4: 0}, [(1, 2), (2, 3), (3, 4), (4, 1)]),
        ({1: 1, 2: 1, 3: -1, 4: -1}, [(1, 2), (2, 3), (3, 1), (1, 4)])]:
        truth = signature(curls, edges)
        for order in permutations(curls):
            rename = dict(zip(curls, order, strict=True))
            reversed_edges = [(rename[b], rename[a]) for a, b in reversed(edges)]
            for sign in (-1, 1):
                if signature({rename[v]: sign*c for v, c in curls.items()}, reversed_edges) != truth:
                    raise ValueError("Signature depends on vertex names, seam ordering or global orientation")
    if signature({1: 1, 2: 0, 3: 0, 4: -1}, [(1, 2), (2, 3), (3, 4)]) == signature(
        {1: 1, 2: 0, 3: 0, 4: -1}, [(1, 4), (2, 3), (3, 4)]
    ):
        raise ValueError("A local rearrangement of signed faces was lost")


def decode_component(block):
    edges, curls, totals = [], {}, Counter()
    for mark in block:
        left, right = int(mark["left_face_id"]), int(mark["right_face_id"])
        edges.append((left, right))
        for face, c, step in ((left, int(mark["left_curl"]), int(mark["seam_sign"])),
                              (right, int(mark["right_curl"]), -int(mark["seam_sign"]))):
            if curls.setdefault(face, c) != c:
                raise ValueError("Two seam reports disagree on a shared face")
            totals[face] += step
    if totals != curls:
        raise ValueError("The marks do not reconstruct the reported face sums")
    return curls, edges


def boundary_audit(seams, ids):
    """Audit the signed incidence identity across the entire released complete-component table."""
    faces = np.concatenate((seams["left_face_id"], seams["right_face_id"]))
    labels = np.concatenate((seams["left_curl"], seams["right_curl"]))
    sides = np.concatenate((seams["seam_sign"], -seams["seam_sign"]))
    owners = np.tile(seams["component_id"], 2)
    order = np.argsort(faces, kind="stable")
    face, curl, step, owner = (v[order] for v in (faces, labels, sides, owners))
    repeated = face[1:] == face[:-1]
    if np.any(repeated & ((owner[1:] != owner[:-1]) | (curl[1:] != curl[:-1]))):
        raise ValueError("Shared face with conflicting enclosed component or reported signed sum")
    first = np.r_[0, np.flatnonzero(~repeated)+1]
    if not np.array_equal(np.add.reduceat(step, first), curl[first]):
        raise ValueError("Measured face sums differ from opposite signed seam contributions")
    total = np.zeros(len(ids), dtype=np.int64)
    bins, measured = np.searchsorted(ids, owner[first]), curl[first]
    np.add.at(total, bins, measured)
    if np.any(total):
        raise ValueError("A complete component has nonzero net curl")
    positive = np.bincount(bins[measured > 0], minlength=len(ids)) != 0
    negative = np.bincount(bins[measured < 0], minlength=len(ids)) != 0
    return {"distinct_faces_read_once": len(first), "faces_with_nonzero_measured_curl": int(np.count_nonzero(curl[first])),
            "footprints_reporting_both_positive_and_negative_face_curls": int((positive & negative).sum()),
            "footprints_with_zero_net_measured_curl": int((total == 0).sum()),
            "footprints_with_nonzero_net_measured_curl": int(np.count_nonzero(total)),
            "measured_marks_with_both_faces_in_same_complete_component": len(seams)}


def index_board(cache, board, keys, examples):
    _, seamfile, inputs = catalogue_inputs(cache, board)
    ledger = HERE/f"{board}-work-entropy.csv.gz"
    inputs["work_entropy_csv_gz"] = sha256(ledger)
    seams = seam_columns(seamfile)
    darts = 3*seams["first_offset"] + seams["first_slot"]
    if len(np.unique(darts)) != len(seams) or not np.isin(seams["seam_sign"], [-1, 1]).all():
        raise ValueError("Duplicate physical seam or non-unit increment")
    order = np.argsort(seams["component_id"], kind="stable")
    seams = seams[order]
    ids, starts, lengths = np.unique(seams["component_id"], return_index=True, return_counts=True)
    if not np.array_equal(np.minimum.reduceat(darts[order], starts), ids):
        raise ValueError("Component id is not its minimum native dart")
    dipole = signature({0: 1, 1: -1}, [(0, 1)])
    examples.setdefault(dipole, ({0: 1, 1: -1}, [(0, 1)]))
    joins = np.full(len(ids), keys.setdefault(dipole, len(keys)), dtype=np.int32)
    # For single-edge components the exact tree signature has a direct check.
    singles = seams[starts[lengths == 1]]
    if not np.all((np.abs(singles["seam_sign"]) == 1) &
                  (singles["left_curl"] == singles["seam_sign"]) &
                  (singles["right_curl"] == -singles["seam_sign"]) &
                  (singles["left_face_id"] != singles["right_face_id"])):
        raise ValueError("A dipole violates its face definition")
    for i in np.flatnonzero(lengths > 1):
        curls, edges = decode_component(seams[starts[i]:starts[i]+lengths[i]])
        code = signature(curls, edges)
        joins[i] = keys.setdefault(code, len(keys))
        examples.setdefault(code, (curls, edges))
    # The per-board weight table is deposited in the original properties order.
    # The map is consumed exactly once per component, independent of that order.
    positions = dict(zip(map(int, ids), map(int, joins), strict=True))
    counts = defaultdict(lambda: {"footprints": 0, "lower_z": 0, "upper_z": 0, "third_receipts": 0,
                                  "weak_readout_groups": Counter(), "bond_work_half_gaps": Counter(),
                                  "example_ids": {}})
    shape = {}
    with gzip.open(ledger, "rt", newline="") as f:
        for row in csv.DictReader(f):
            address = int(row["component_id"])
            k = positions.pop(address)
            c = counts[k]
            if shape.setdefault(k, row["shape"]) != row["shape"]:
                raise ValueError("Exact graph crosses published surface shapes")
            lower, upper, receivers = (int(row[field]) for field in ("lower_z", "upper_z", "third_receipts"))
            c["footprints"] += 1
            c["lower_z"] += lower
            c["upper_z"] += upper
            c["third_receipts"] += receivers
            group = ("both" if lower and upper else "lower_only" if lower else "upper_only" if upper
                     else "other_axes_only" if receivers else "no_third_receipt")
            c["weak_readout_groups"][group] += 1
            c["bond_work_half_gaps"][int(row["bond_work_half_gaps"])] += 1
            c["example_ids"].setdefault(group, address)
    if positions:
        raise ValueError("Unannotated surface footprints")
    return ids, joins, counts, shape, inputs, boundary_audit(seams, ids)


def isomorphism_audit(examples):
    # Independently test the representatives using vertex-color isomorphism
    # on multigraphs. Every pair of distinct signatures must be distinguishable.
    graphs = []
    for curls, edges in examples.values():
        g = nx.MultiGraph()
        g.add_edges_from(edges)
        nx.set_node_attributes(g, curls, "curl")
        graphs.append(g)
    n = 0
    for a, b in combinations(graphs, 2):
        if a.number_of_nodes() == b.number_of_nodes() and a.number_of_edges() == b.number_of_edges():
            for sign in (-1, 1):
                if nx.is_isomorphic(a, b, node_match=lambda x, y: x["curl"] == sign*y["curl"]):
                    raise ValueError("Two class codes represent the same signed footprint")
        n += 1
    return n


def held_out(train, test):
    nlower, nupper = (sum(c[sign] for c in train.values()) for sign in ("lower_z", "upper_z"))
    pooled = (nlower+0.5)/(nlower+nupper+1)
    gain, successes, ntest, trained, seen, ambiguous = 0., 0, 0, 0, 0, 0
    for code, c in test.items():
        lo, hi = c["lower_z"], c["upper_z"]
        total = lo+hi
        prob = pooled
        if code in train:
            seen += total
            baseline = train[code]
            a, b = baseline["lower_z"], baseline["upper_z"]
            if a+b:
                trained += total
                prob = (a+0.5)/(a+b+1)
        ambiguous += total if lo and hi else 0
        gain += lo*log(prob/pooled) + hi*log((1-prob)/(1-pooled))
        successes += lo if prob > 0.5 else hi
        ntest += total
    return {"training": "l13", "test": "l202", "training_active_Z_receipts": nlower+nupper,
            "test_active_Z_receipts": ntest, "test_receipts_in_classes_present_in_training": seen,
            "test_receipts_in_classes_with_training_signs": trained,
            "test_receipts_in_classes_exhibiting_both_signs_on_test": ambiguous,
            "held_out_correct_signs": successes, "pooled_correct_signs": sum(c["upper_z"] for c in test.values())
            if pooled <= 0.5 else sum(c["lower_z"] for c in test.values()),
            "class_minus_pooled_log_score_nats": gain,
            "method": "Half-count per sign for each class observed with training signs and for the pooled rate. "
                      "Use the pooled training rate on classes lacking training signs. A tie predicts upper."}


def measure(caches, dest):
    controls()
    keys, examples, results = {}, {}, {}
    for b in BOARDS:
        results[b] = index_board(caches[b], b, keys, examples)
    classes = sorted(keys, key=lambda code: (len(examples[code][1]), code))
    # Class numbers name this version of the two-board catalogue.
    identifiers = {keys[code]: i for i, code in enumerate(classes, 1)}
    with (dest/JOIN).open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding="ascii", newline="") as stream:
            output = csv.writer(stream, lineterminator="\n")
            output.writerow(["board", "component_id", "signed_shape_class_id"])
            for b, (ids, joins, *_rest) in results.items():
                output.writerows((b, int(k), identifiers[int(c)]) for k, c in zip(ids, joins, strict=True))
    definitions = []
    for code in classes:
        key = keys[code]
        curls, edges = examples[code]
        region = {b: dict(results[b][2][key]) for b in BOARDS if key in results[b][2]}
        shapes = {results[b][3][key] for b in region}
        if len(shapes) != 1:
            raise ValueError("Shape labels differ across boards")
        definitions.append({"class_id": identifiers[key], "native_shape": shapes.pop(), "seams": len(edges),
                            "faces": len(curls), "signature": code, "boards": region})
    coverage = {b: {"footprints": len(results[b][0]), "distinct_signed_shapes": len(results[b][2]),
                    "classes_with_both_observed_Z_signs": sum(int(c["lower_z"]>0 and c["upper_z"]>0)
                    for c in results[b][2].values()),
                    "classes_with_no_Z_readings": sum(c["lower_z"]+c["upper_z"]==0 for c in results[b][2].values())}
                for b in BOARDS}
    shared = set(results["l13"][2]) & set(results["l202"][2])
    return {"records": coverage, "enclosed_face_sums": {b: results[b][5] for b in BOARDS},
            "distinct_classes": len(classes), "shared_classes": len(shared),
            "representative_pairs_independently_checked": isomorphism_audit(examples),
            "definition": "One vertex per reported face, its color the signed curl, one edge per marked "
                          "strict seam joining its reported left and right faces. Quotient all vertex renamings "
                          "and one simultaneous reversal of every curl. Preserve incidence, multiplicity, and "
                          "relative signs. Tree signature gives root curl and the sorted child signatures. "
                          "Minimize over central roots and global curl signs. The numerical class ID is its "
                          "ordinal by seam count and signature in this combined release.",
            "footprint_inputs_sha256": {b: results[b][4] for b in BOARDS}, "index_sha256": sha256(dest/JOIN),
            "prediction": held_out(results["l13"][2], results["l202"][2]), "classes": definitions}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--l13-cache", type=Path, required=True)
    parser.add_argument("--l202-cache", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        dest = Path(folder) if args.verify else HERE
        report = measure({"l13": args.l13_cache, "l202": args.l202_cache}, dest)
        rendered = json.dumps(report, indent=2, allow_nan=False)+"\n"
        if args.verify:
            if rendered != (HERE/RESULT).read_text() or sha256(HERE/JOIN) != report["index_sha256"]:
                raise ValueError("Signed-shape census differs from its deposit")
            print("Verified both full footprint annotations and all signed topology classes.")
        else:
            (dest/RESULT).write_text(rendered)
            print(report["records"], report["shared_classes"], report["prediction"])
