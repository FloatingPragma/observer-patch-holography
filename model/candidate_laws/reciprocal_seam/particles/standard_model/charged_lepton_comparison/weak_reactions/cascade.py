"""Compare connected weak-reaction cuts against independent spectators on one Level 202 camera."""

import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np

from ..... import electric
from ..composite_doublets.archive import sharp_label


HERE = Path(__file__).resolve().parent
CAMERA = "docs/LSS/data/player-electric/row9.json"
RUNS = {
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}


def local_rows(root, camera):
    """Read only the camera owners from each release, by key, independently of local row order."""
    sites = [row[0] for row in camera]
    for run, expected in RUNS.items():
        manifest = (root / run / "manifest.json").read_bytes()
        assert sha256(manifest).hexdigest() == expected
        assert json.loads(manifest)["seed"] == 2026120202
        material = root / run / "material"
        keys = np.memmap(material / "keys.u64", "<u8", "r")
        indices = np.searchsorted(keys, sites)
        assert list(keys[indices]) == sites
        if run == "level202-r3000":
            assert list(indices) == [row[2] for row in camera]

        def read(name, dtype, width):
            return np.memmap(material / name, dtype, "r").reshape(-1, width)[indices]

        assert read("core-mask.u8", "u1", 1).all()
        rows = read("rows.u8", "u1", 48)
        assert rows[:, 4:7].tolist() == [row[6] for row in camera]
        assert rows[:, 8:14].copy().view("<u2").tolist() == [row[7] for row in camera]
        assert read("ports.u8", "u1", 3).tolist() == [row[3] for row in camera]
        assert read("reverse.u8", "u1", 3).tolist() == [row[5] for row in camera]
        assert read("electric.i8", "i1", 8).tolist() == [row[8] for row in camera]
        by_row = dict(zip(indices, sites, strict=True))
        peers = read("neighbors.u32", "<u4", 3)
        assert [[by_row.get(i) for i in triple] for triple in peers] == [row[4] for row in camera]


def check_kernel(collider):
    """Obtain all complete primary columns from LDC and compare signed terms with the research runner."""
    ldc = json.loads(subprocess.check_output(["node", HERE / "controls.mjs", collider]))
    columns = ldc.pop("columns")
    for i, j in product(range(7), repeat=2):
        terms = electric.repair_terms(i, j)
        for w, term in zip(columns[7*i+j], terms, strict=True):
            assert [w["left"], w["right"]] == [term.left, term.right]
            assert w["amplitudeHalves"] == 2 * term.amplitude
            assert (w["coin"], w["collar"]) == (term.collar or (None, None))
            assert w["changeThirds"] == term.flux
    return ldc


def records(camera):
    """Use reciprocal service words and the sharp cut. No booking or terminal Pauli bit enters."""
    graph = nx.Graph()
    events, partner = [], {}
    for x, _, _, _, peers, _, words, ranks, flux, _ in camera:
        visits = sorted((r, word) for r, word in zip(ranks, words) if r)
        if not visits:
            continue
        n = visits[0][1] & 3
        label = sharp_label(2026120202, x) if n == 1 else electric.SHARP_STOCKS[n]
        assert electric.CHARGE_THIRDS[label] == flux[5]
        graph.add_node(x, opening=label, q=flux[6])
        for y, word, r in zip(peers, words, ranks):
            if not r:
                continue
            if y is None or x < y:
                events.append((r, x, y, word))
            if y is not None:
                graph.add_edge(x, y, rank=r)
                if word >> 4 == 1:
                    partner[x] = y
    # Start at each pair of strict contacts. LDC independently starts from a quiet contact.
    paths = []
    for b, a in partner.items():
        for c in graph[b]:
            if c == a or c not in partner:
                continue
            d = partner[c]
            if graph.nodes[b]["opening"] == graph.nodes[c]["opening"]:
                continue
            if graph[a][b]["rank"] < graph[b][c]["rank"] < graph[c][d]["rank"]:
                paths.append((a, b, c, d))
    return graph, sorted(events), len(partner)//2, sorted(paths)


def withheld_changes(events, graph, path):
    """Retain the full primary schedule. Follow every changed load through the third contact."""
    a, b, c, d = path
    start, end = graph[a][b]["rank"], graph[c][d]["rank"]
    changed = {x: 2 if graph.nodes[x]["opening"] == electric.DOUBLE else 0 for x in (a, b)}
    flips = []
    for r, x, y, word in events:
        if not start < r <= end or (x not in changed and y not in changed):
            continue
        opening = [word & 3, (word >> 2) & 3]
        trial = [changed.get(z, n) for z, n in zip((x, y), opening)]
        held = word >> 4 == 1
        strict = abs(trial[0]-trial[1]) == 2
        if strict != held:
            assert y is not None  # No changed write reaches an unobserved neighbour.
            flips.append([r, x, y, strict])
        old = [1, 1] if held else opening
        new = [1, 1] if strict else trial
        for z, real, test in zip((x, y), old, new):
            if real == test:
                changed.pop(z, None)
            else:
                changed[z] = test
    return flips


def connected_groups(graph, initial, n, allowed):
    out = {frozenset(initial)}
    for _ in range(n):
        out = {s | {v} for s in out for u in s for v in graph[u]
               if v not in s and allowed(v)}
    return out


def colour_weight(word):
    """Numerator of the antisymmetric probability in units of 1/6 on a sharp word."""
    total = 0
    for order in permutations(range(3)):
        if tuple(word[i] for i in order) == word:
            total += (-1)**sum(i > j for i, j in combinations(order, 2))
    assert total == int(len(set(word)) == 3)
    return total


def count_assignments(graph, path):
    """All nested 11 → 6 → 1 cuts, including each service vacancy in the pending group."""
    def label(x):
        return graph.nodes[x]["opening"]

    @cache
    def connected(nodes):
        return nx.is_connected(graph.subgraph(nodes))

    def single(x):
        return label(x) in (1, 2, 3, 5)

    @cache
    def triples(x):
        return connected_groups(graph, [x], 3, lambda y: label(y) in (1, 2, 3))

    supports = sorted(tuple(sorted(s)) for s in connected_groups(graph, path, 7, single)
                      if sum(label(x) == 5 for x in s) == 1)
    # Every pending vacancy belongs to the aperture but carries no material.
    occupied_connected = sum(connected(frozenset(x for x in s if label(x))) for s in supports)
    counts = Counter()
    examples = []
    a, b, c, d = path
    for support in supports:
        old, = [x for x in support if label(x) == 5]
        tips = [x for x in support if x not in path and x != old]
        for first, second in product([a, b], [c, d]):
            stored = graph.nodes[first]["q"] == graph.nodes[second]["q"] == -3
            for original, middle in [(old, first), (first, old)]:
                for other, final in [(middle, second), (second, middle)]:
                    for c1 in combinations(tips, 3):
                        c2 = tuple(x for x in tips if x not in c1)
                        # Independent growth from the two neutral centres checks the connected cuts.
                        neutral1, neutral2 = frozenset((*c1, original)), frozenset((*c2, other))
                        assert connected(neutral1) == (neutral1 in triples(original))
                        assert connected(neutral2) == (neutral2 in triples(other))
                        intermediate = frozenset((*c2, middle, c, d))
                        if not (connected(neutral1) and connected(neutral2) and connected(intermediate)):
                            continue
                        colour1, colour2 = tuple(map(label, c1)), tuple(map(label, c2))
                        sharp_success = colour_weight(colour1) * colour_weight(colour2)
                        counts["connected"] += 1
                        counts["archived"] += int(stored)
                        counts["both_colour_flags_possible_on_resolved_copy"] += sharp_success
                        counts["archived_and_both_flags_possible"] += int(stored) * sharp_success
                        if stored or sharp_success:
                            examples.append(dict(
                                stored=stored, initial_lower=old, lower_ends=[first, second],
                                first_neutral_group=[original, *c1], second_neutral_group=[other, *c2],
                                final_lower=final, extra_basis_read=[colour1, colour2],
                                joint_colour_probability=f"{sharp_success}/36",
                            ))
                        if stored:
                            assert original == old and final == middle == first
    return dict(supports=len(supports), connected_without_vacancies=occupied_connected,
                assignments=len(supports)*4*4*20, **counts), examples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, default=HERE.parents[7] / "large-defect-collider")
    parser.add_argument("--archive", type=Path, help="release observations directory, for the two raw checks")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    ldc = check_kernel(args.collider)
    raw = (args.collider / CAMERA).read_bytes()
    assert sha256(raw).hexdigest() == ldc["camera"]
    packet = json.loads(raw)
    camera = packet["nodes"]
    if args.archive:
        local_rows(args.archive, camera)
    graph, events, births, paths = records(camera)
    assert paths == sorted(map(tuple, ldc.pop("chains")))
    totals, receipts = Counter(), []
    for path in paths:
        flips = withheld_changes(events, graph, path)
        changed = {frozenset((x, y)) for r, x, y, strict in flips}
        displaced = frozenset(path[2:]) in changed
        assert displaced == (frozenset(path[1:3]) in changed)
        totals["last_displaced_with_first_withheld"] += int(displaced)
        counts, examples = count_assignments(graph, path)
        totals.update(counts)
        totals["paths_with_supports"] += int(counts["supports"] > 0)
        totals["paths_with_archived_assignments"] += int(counts.get("archived", 0) > 0)
        receipts.append(dict(
            sites=path, ranks=[graph[x][y]["rank"] for x, y in zip(path, path[1:])],
            before=[graph.nodes[x]["opening"] for x in path],
            stored_charge_thirds=[graph.nodes[x]["q"] for x in path],
            changed_writes_without_first=flips, counts=counts, assignments=examples,
        ))
    result = dict(release=packet["release"], manifest_sha256=RUNS, camera_center=packet["center"],
                  owners=len(camera), births=births, ordered_paths=len(paths), totals=totals,
                  controls=ldc, paths=receipts)
    output = json.dumps(result, indent=2) + "\n"
    if args.verify:
        assert (HERE / "readings.json").read_text() == output
        print("Verified both kernels, all ordered paths, matched endings and spectator controls.")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
