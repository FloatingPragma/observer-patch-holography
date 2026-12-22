"""Classify sharp cell preparations by repeatable joint terminal readings on at most k ports."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.executable_model import cell, rotations
from model.experiments.interval_echo_gauge.flag_measure.measure import meter, routes

HERE = Path(__file__).resolve().parent
CATALOGUE = HERE.parent / "catalogue.json"
RECEIPT = HERE / "port_resolution.json"
N = 12

# The first two match through every ordered pair, the last through every triple.
WITNESSES = (
    (("211111111010", "121111111010"), (0, 2, 7), (2, 1, 0)),
    (("221111111000", "112111211000"), (0, 2, 11), (2, 1, 2)),
    (("211121201000", "112112021000"), (0, 1, 2, 4), (0, 1, 0, 2)),
)


def apertures(turns, width):
    """One ordered aperture per orbit. Each translated setting appears for all 60 starts."""
    remaining = set(permutations(range(N), width))
    result = []
    while remaining:
        ports = min(remaining)
        directed = turns[:, ports]
        remaining.difference_update(map(tuple, directed))
        result.append(directed)
    return result


def signatures(words, settings):
    bins = 3 ** settings[0].shape[1]
    offsets = bins * np.arange(len(words), dtype=np.int32)[:, None]
    pieces = []
    for directed in settings:
        codes = words[:, directed[:, 0]].astype(np.int32)
        for indices in directed.T[1:]:
            codes = 3 * codes + words[:, indices]
        counts = np.bincount((codes + offsets).ravel(), minlength=bins * len(words))
        pieces.append(counts.reshape(-1, bins).astype(np.uint8))
    return np.concatenate(pieces, axis=1)


def classify(words, turns):
    # Distinct lower-order records remain distinct at higher order by marginalization.
    # Recompute only ties. Full histogram bytes give exact equality with no digest cutoff.
    partition = [list(range(len(words)))]
    partitions, setting_counts = [], []
    for width in range(1, 5):
        settings = apertures(turns, width)
        setting_counts.append(len(settings))
        tied = [i for group in partition if len(group) > 1 for i in group]
        histograms = signatures(words[tied], settings)
        signature = dict(zip(tied, map(bytes, histograms), strict=True))
        refined = []
        for group in partition:
            if len(group) == 1:
                refined.append(group)
                continue
            buckets = defaultdict(list)
            for index in group:
                buckets[signature[index]].append(index)
            refined.extend(buckets.values())
        partition = refined
        partitions.append(partition)
    return partitions, setting_counts


def compatible_shapes(labels, requested, width):
    """Return preparations giving the same complete histograms through this aperture size."""
    if not 1 <= width <= 4:
        raise ValueError("Choose an aperture width between one and four.")
    indices = np.arange(len(labels))
    words = np.array([list(map(int, w)) for w in labels], dtype=np.uint8)
    target = labels.index(requested)
    turns = np.asarray(rotations())
    for k in range(1, width + 1):
        hist = signatures(words[indices], apertures(turns, k))
        reference = hist[np.flatnonzero(indices == target).item()]
        indices = indices[np.all(hist == reference, axis=1)]
        if len(indices) == 1:
            break
    return [labels[i] for i in indices]


def summarize(partition, membership):
    sizes = Counter(sum(i in membership for i in group) for group in partition)
    sizes.pop(0, None)
    return {
        "record_classes": sum(sizes.values()),
        "classes_by_number_of_shapes": dict(
            sorted((str(k), v) for k, v in sizes.items())
        ),
    }


def witness(
    rows, words, turns, antipode, pair, ports, outcome, partitions, routes_by_ref
):
    indices = [rows.index(label) for label in pair]
    depth = len(ports)
    assert any(set(indices) <= set(g) for g in partitions[depth - 2])
    assert not any(set(indices) <= set(g) for g in partitions[depth - 1])
    first, second = words[indices]
    assert sum(first) == sum(second) == N - 1
    mirror = bool(np.any(np.all(first[antipode][turns] == second, axis=1)))
    assert not np.any(np.all(first[turns] == second, axis=1))
    # A second observer rotates the whole address chart, including the requested ports.
    # Each actual reference route and its inverse restore every transit register.
    second_chart = next(t for t in turns if t[0] != 0)
    charts = (np.arange(N), second_chart)
    banks = []
    for chart in charts:
        local_ports = chart[list(ports)]
        setting = []
        for word in (first, second):
            counts = Counter()
            for turn in turns:
                local = np.empty(N, dtype=int)
                local[chart] = word[turn]
                reading = []
                for port in local_ports:
                    bits = []
                    for ref, routed in zip((0, 2), routes_by_ref, strict=True):
                        path = routed["paths"][port]
                        swaps = list(zip(path, path[1:]))
                        swaps += swaps[:-1][::-1]
                        saved = local.copy()
                        for a, b in swaps:
                            local[a], local[b] = local[b], local[a]
                        bits.append(local[path[-1]] + ref == 2)
                        for a, b in reversed(swaps):
                            local[a], local[b] = local[b], local[a]
                        assert np.array_equal(local, saved)
                    reading.append(2 if bits[0] else 0 if bits[1] else 1)
                counts["".join(map(str, reading))] += 1
            assert sum(counts.values()) == 60
            setting.append(dict(sorted(counts.items())))
        banks.append(
            {
                "chart": chart.tolist(),
                "local_ports": local_ports.tolist(),
                "counts": setting,
            }
        )
    assert banks[0]["counts"] == banks[1]["counts"]
    target = "".join(map(str, outcome))
    events = [bank.get(target, 0) for bank in banks[0]["counts"]]
    assert min(events) == 0 < max(events)
    return {
        "words": list(pair),
        "holes_and_excesses": [int(np.sum(first == code)) for code in (0, 2)],
        "related_by_reflection": mirror,
        "same_complete_records_through_ports": depth - 1,
        "deciding_ports_first_chart": list(ports),
        "outcome": target,
        "hits_per_60_orientations": events,
        "routed_banks": banks,
    }


def measure():
    archive = json.loads(CATALOGUE.read_bytes())
    rows = [row[0] for row in archive["shapes"]]
    assert len(rows) == len(set(rows)) == archive["sharp_cell"]["orbits"]
    assert meter() == [0, 1, 2]
    routes_by_ref = routes(0)
    words = np.array([list(map(int, w)) for w in rows], dtype=np.uint8)
    turns = np.asarray(rotations())
    partitions, setting_counts = classify(words, turns)
    assert all(len(group) == 1 for group in partitions[-1])
    distance = shortest_path(cell().adjacency(), directed=False, unweighted=True)
    assert np.all((distance == 3).sum(axis=1) == 1)
    antipode = np.argmax(distance, axis=1)
    assert np.all(antipode[turns] == turns[:, antipode])
    mirrors = []
    for group in partitions[2]:
        if len(group) > 1:
            a, b = group
            assert np.any(np.all(words[a][antipode][turns] == words[b], axis=1))
            mirrors.append(group)
    charged = set(np.flatnonzero(words.sum(axis=1) == N - 1))
    inventory = (words != 1).sum(axis=1)

    def counts(mask):
        return [summarize(p, mask) for p in partitions]

    return {
        "catalogue_sha256": sha256(CATALOGUE.read_bytes()).hexdigest(),
        "scope": "Sharp loads on one cell at one terminal appointment, with all 60 proper source orientations equally represented and hidden from the receiver. Every ordered aperture resolves the full ternary record on the same start.",
        "ordered_aperture_orbits_by_width": setting_counts,
        "shapes": len(rows),
        "by_width": counts(set(range(len(rows)))),
        "unresolved_mirror_pairs_at_three_ports": len(mirrors),
        "net_minus_one_shapes": len(charged),
        "net_minus_one_by_width": counts(charged),
        "net_minus_one_record_classes_by_number_of_exceptions": {
            str(d): [
                s["record_classes"]
                for s in counts(charged & set(np.flatnonzero(inventory == d)))
            ]
            for d in sorted(set(inventory[list(charged)].tolist()))
        },
        "routed_witnesses": [
            witness(rows, words, turns, antipode, *example, partitions, routes_by_ref)
            for example in WITNESSES
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(RECEIPT.read_bytes()) == result
    print(
        "Terminal record classes for one through four ports:",
        [r["record_classes"] for r in result["by_width"]],
    )


if __name__ == "__main__":
    main()
