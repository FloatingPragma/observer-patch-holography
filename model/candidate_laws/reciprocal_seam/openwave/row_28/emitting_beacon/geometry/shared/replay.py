"""Compare Level 1 causal pasts, then test held orders on four clock lines."""

import argparse
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np

from ...access.causal_growth import (
    all_consultations,
    credited_parents,
    read_registered,
    versioned_repair,
)
from ...access.observer_reach import ABSENT, ARCHIVE, RELEASE, require


CENTRE = 0
OWNERS = (0, 16, 3, 4)
TRAIN, HELD = 3, 11
HERE = Path(__file__).resolve().parent


def literal_parents(ports, loads, words):
    """Decode the literal kernel independently of the archived parent map."""
    histories, _, _ = versioned_repair.run(ports, loads, "descending", reference_digest=False)
    seen = np.full_like(words, ABSENT)
    parents = {}
    for a, journal in enumerate(histories):
        parents[a, 0] = set()
        seen[a, a] = 4 * loads[a] + 3
        for v, snapshot in enumerate(journal[1:], 1):
            parents[a, v] = {(a, v - 1)}
            for slot, peer, old_version, mask in snapshot.deliveries:
                parents[a, v].add((peer, old_version))
                for origin in versioned_repair.indices(mask):
                    require(seen[a, origin] == ABSENT, "Duplicate credited report")
                    seen[a, origin] = 16*v + 4*versioned_repair.read(snapshot, origin) + slot
    require(np.array_equal(seen, words), "Literal replay changed archived receipt words")
    return parents


def follow(tip, parents):
    """Collect only predecessor witnesses reachable from the specified tip."""
    result = set()
    pending = [tip]
    while pending:
        e = pending.pop()
        if e not in result:
            result.add(e)
            pending.extend(parents[e])
    return result


def local_order(tip, parents):
    nodes = follow(tip, parents)
    return {e: follow(e, parents) for e in sorted(nodes)}


def label(order, e, f):
    return int(e in order[f]) - int(f in order[e])


def shell_pairs(nodes):
    return tuple(combinations(sorted(nodes), 2))


def same_overlap(left, right):
    shared = set(left) & set(right)
    require(all((left[e] & shared) == (right[e] & shared) for e in shared),
            "Observers reconstruct different precedence on their overlap")
    return shared


def squared_distance(positions, a, b):
    return sum((u-v)**2 for u, v in zip(positions[a], positions[b], strict=True))


def flat_label(positions, e, f):
    # The charts choose one coordinate origin. This is not a synchronization
    # measured by the observers. Units give unit signal speed in the charts.
    lag = f[1]-e[1]
    if lag and lag**2 >= squared_distance(positions, e[0], f[0]):
        return 1 if lag > 0 else -1
    return 0


def controls(train, order):
    # Check bilateral observations only. Under a stationary Euclidean optical
    # model with equal affine clock rates, neither bound needs equal zeros.
    comparisons = []
    for a, b in combinations(OWNERS, 2):
        lag = int(CENTRE not in (a, b))
        epochs = ((a, 0), (b, lag), (b, 0), (a, lag))
        require(set(epochs) <= train, "Missing early reciprocal lower/upper constraint")
        require(label(order, *epochs[:2]) == label(order, *epochs[2:]) == 0,
                "Bilateral threshold hypothesis differs from archive")
        comparisons.append({
            "observers": [a, b], "elapsed_index_difference": lag,
            "order_labels_forward_and_reverse": [0, 0],
            "conditional_distance_bound": "> 1" if lag else "0-lag nonrelation",
        })
        if not lag:
            upper = ((a, 0), (b, 1), (b, 0), (a, 1))
            require(set(upper) <= train and
                    label(order, *upper[:2]) == label(order, *upper[2:]) == 1,
                    "Missing bilateral known one-lag relation")
            comparisons[-1]["conditional_distance_bound"] = "[0, 1]"
            comparisons[-1]["causal_labels_at_lag_one"] = [1, 1]
    return comparisons


def determinant3(rows):
    a, b, c = rows
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def exact_models():
    return {
        "planar": {0: (F(0), F(0), F(0)), 16: (F(3,4), F(0), F(0)),
                   3: (F(-3,8), F(5,8), F(0)), 4: (F(-3,8), F(-5,8), F(0))},
        "nonplanar_a": {a: tuple(F(3,4) if a==OWNERS[j+1] else F(0) for j in range(3)) for a in OWNERS},
        "nonplanar_b": {a: tuple(F(7,8) if a==OWNERS[j+1] else F(0) for j in range(3)) for a in OWNERS},
    }


def measure(archive):
    ports, loads, words, manifest_sha, journal_sha = read_registered(archive, 1)
    require(tuple([CENTRE, *(b for _, b in ports[CENTRE])]) == OWNERS,
            "Named owners are not the three enrolled neighbours")
    last, decoded = credited_parents(ports, loads, words)
    literal = literal_parents(ports, loads, words)
    require(literal == decoded, "Archive and independent native parents differ")
    consultations = all_consultations(ports, last)
    result = []
    shared = {}
    for v in range(TRAIN, HELD+1):
        books = {o: local_order((o, v), literal if i % 2 else decoded)
                 for i, o in enumerate(OWNERS)}
        wide = {o: local_order((o, v), consultations) for o in OWNERS}
        overlaps = []
        for a, b in combinations(OWNERS, 2):
            common = same_overlap(books[a], books[b])
            pairs = shell_pairs(common)
            require(all(label(wide[a], e, f) == label(wide[b], e, f) for e, f in pairs),
                    "Broader consensus changed on a fixed pair overlap")
            overlaps.append({
                "observers": [a, b], "shared_event_ids": len(common),
                "pair_labels_verified": len(pairs),
                "credited_comparable": sum(bool(label(books[a], e, f)) for e, f in pairs),
                "wider_policy_changes_on_same_shared_ids": sum(
                    label(books[a], e, f) != label(wide[a], e, f) for e, f in pairs),
            })
        all_shared = set.intersection(*(set(book) for book in books.values()))
        result.append({
            "local_tip_version_for_each_observer_not_common_time": v,
            "sizes_of_local_pasts": [len(books[o]) for o in OWNERS],
            "intersection_of_all_four": len(all_shared),
            "four_way_shared_unordered_pairs": len(shell_pairs(all_shared)),
            "four_way_owned_by_named_observers": sum(a in OWNERS for a, _ in all_shared),
            "pair_overlaps": overlaps,
        })
        shared[v] = (books[CENTRE], {e for e in all_shared if e[0] in OWNERS})
    train_order, train_ids = shared[TRAIN]
    held_order, held_ids = shared[HELD]
    require(train_ids <= held_ids, "Expected nested shared readout")
    fit_pairs = shell_pairs(train_ids)
    held_pairs = tuple(x for x in shell_pairs(held_ids) if not set(x) <= train_ids)
    witnesses = {}
    for name, coordinates in exact_models().items():
        require(all(flat_label(coordinates, e, f) == label(train_order, e, f) for e, f in fit_pairs),
                "Witness failed its declared training domain")
        require(all(flat_label(coordinates, e, f) == label(held_order, e, f) for e, f in held_pairs),
                "Witness predicts the wrong held order")
        witnesses[name] = {
            "chart_only_positions": {str(a): [str(x) for x in p] for a, p in coordinates.items()},
            "squared_16_to_3_separation": str(squared_distance(coordinates, 16, 3)),
            "chart_only_spatial_tetrahedron_volume": str(abs(determinant3(
                [coordinates[a] for a in OWNERS[1:]]))/6),
        }
    return {
        "release": RELEASE, "level": 1, "manifest_sha256": manifest_sha, "journal_sha256": journal_sha,
        "observers": list(OWNERS), "native_events_replayed_for_archive_validation": len(literal),
        "overlap_domain": "Predecessor-witness closure in each observer's own registered tip; compare after matching (writer,local version)",
        "overlaps_by_tip": result,
        "fit_domain": "Only events in the four-way predecessor intersection whose writers are among the four named observers.",
        "named_clock_fit_event_ids": sorted(train_ids), "named_clock_test_event_ids": sorted(held_ids),
        "training_pair_labels": len(fit_pairs), "training_comparable": sum(bool(label(train_order, e, f)) for e, f in fit_pairs),
        "held_pair_labels": len(held_pairs), "held_comparable": sum(bool(label(held_order, e, f)) for e, f in held_pairs),
        "bilateral_checks": controls(train_ids, train_order),
        "conditional_1_plus_1_obstruction": "Three resting marks at pairwise distances >1 do not fit within distance 1 of the center on a line, even with unknown clock zero offsets.",
        "witness_charts": witnesses,
        "scope": "Conditional stationary flat charts with equally paced clock lines. No native prompt light, inertial clocks, dimensional necessity outside this class, full metric or proper volume inferred.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(args.archive), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "shared-order.json").read_text(), "Changed held order or chart receipt")
        print("Verified Level 1 four-observer overlaps and all held flat-chart order labels")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
