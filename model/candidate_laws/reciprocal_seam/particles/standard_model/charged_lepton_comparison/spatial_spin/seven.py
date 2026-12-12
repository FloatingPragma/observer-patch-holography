"""Fixed-charge weak doublets on three two-seam arms of a Level 202 receiver."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from scipy.linalg import expm

from .....electric import repair_terms, swap_term
from ..weak_reactions.cascade import CAMERA, RUNS, records
from .columns import BRANCH, SOURCE, exchange_map, lower_comparison, rank_by_flags
from .measure import DOWN, UP, generator, propagate, switch
from .rigidity import symmetry_bound

HERE = Path(__file__).resolve().parent
SITES = (SOURCE[2], SOURCE[1], SOURCE[0], SOURCE[3], SOURCE[4], BRANCH, 1569393572)
ARMS = ((1, 2), (3, 4), (5, 6))
EDGES = tuple(edge for a, b in ARMS for edge in [(0, a), (a, b)])
WORDS = [w for w in product((UP, DOWN), repeat=7) if w.count(DOWN) == 4]
IDENTITY = np.eye(len(WORDS), dtype=np.int64)


def candidates():
    # Order follows the two labels on each arm, with every collar coin
    # retained. A native reversal of an arm's preparation changes a common sign.
    input_arm = {}
    for coin in (0, 1):
        terms = [t for t in repair_terms(6, 0) if t.collar[0] == coin]
        values = {(t.left, t.right): int(t.amplitude * 2) for t in terms}
        assert values[(UP, DOWN)] == -values[(DOWN, UP)]
        input_arm = {k: v * values[(UP, DOWN)] for k, v in values.items()}
    initial = np.array(
        [
            int(w[0] == DOWN)
            * int(np.prod([input_arm.get((w[i], w[j]), 0) for i, j in ARMS]))
            for w in WORDS
        ],
        dtype=np.int64,
    )
    assert initial @ initial == 8
    swap_arms = [exchange_map(WORDS, i, j) for i, j in ARMS]
    inner = [exchange_map(WORDS, 0, i) for i, j in ARMS]
    lowering = lower_comparison(WORDS)
    columns, tags = [], []
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        even = (IDENTITY + swap_arms[b]) @ (IDENTITY + swap_arms[c])
        odd_both_even = (IDENTITY - swap_arms[a]) @ even
        tags.append(odd_both_even)
        x = even @ inner[c] @ inner[b] @ initial
        y = even @ inner[b] @ inner[c] @ initial
        assert (x @ x, y @ y, x @ y) == (72, 72, -24)
        arm_exchange = exchange_map(WORDS, ARMS[b][0], ARMS[c][0]) @ exchange_map(
            WORDS, ARMS[b][1], ARMS[c][1]
        )
        assert np.array_equal(arm_exchange @ x, y)
        for vector in (x + y, x - y):
            assert np.array_equal(odd_both_even @ vector, 8 * vector)
            assert not (lowering @ vector).any()
            columns.append(vector)
    output = np.stack(columns, axis=1)
    assert np.array_equal(output.T @ output, np.diag([96, 192] * 3))
    return initial, output, tags


def archived_launch(graph, camera):
    # Find every hub with three distinct strict pairs on its three arms.
    partners = {}
    for x, _, _, _, neighbors, _, words, *_ in camera:
        for peer, receipt in zip(neighbors, words, strict=True):
            if receipt >> 4 == 1 and peer is not None:
                partners[x] = peer
    matches = []
    for x, _, _, _, neighbors, *_ in camera:
        if (
            x not in graph
            or len(graph[x]) != 3
            or not all(y in partners for y in neighbors)
        ):
            continue
        core = [x] + [z for y in neighbors for z in (y, partners[y])]
        if len(set(core)) == 7:
            matches.append(core)
    assert len(matches) == 1
    sites = matches[0]
    assert [graph.nodes[x]["opening"] for x in sites] == [0, 6, 0, 6, 0, 6, 0]
    assert all(partners[y] == x for x, y in partners.items())
    tree = nx.bfs_tree(graph, sites[0], sort_neighbors=sorted)
    distance = nx.single_source_shortest_path_length(tree, sites[0])
    donor = min(
        (
            x
            for x in partners
            if x in tree and x not in sites and graph.nodes[x]["q"] == -3
        ),
        key=lambda x: (distance[x], x),
    )
    path = nx.shortest_path(tree, sites[0], donor)
    route = list(range(len(path) - 1)) + list(range(len(path) - 3, -1, -1))
    assert len(route) == 11
    # An endpoint transposition must leave the other five codes in place.
    # Include the sharp labels of all non-arm sites along the donor route.
    initial, _, _ = candidates()
    cases = 0
    for word, amp in zip(WORDS, initial, strict=True):
        if not amp:
            continue
        start = tuple(
            0
            if i == 0
            else DOWN
            if x == donor
            else word[sites.index(x)]
            if x in sites
            else graph.nodes[x]["opening"]
            for i, x in enumerate(path)
        )
        assert all(x not in partners for x in path[3:-1])
        assert all(x in range(7) for x in start)
        stock = start
        flux = [0] * (len(path) - 1)
        for i in route:
            t = swap_term(stock[i], stock[i + 1], flux[i])
            stock = switch(stock, i, i + 1)
            flux[i] = t.flux
            assert t.amplitude == 1
        assert stock == (DOWN,) + start[1:-1] + (0,)
        assert flux == [-3] * len(flux)
        cases += 1
    assert cases == 8
    return sites, {
        "camera_size": len(graph),
        "complete_strict_three_arm_matches": len(matches),
        "fourth_pair": [donor, partners[donor]],
        "fourth_rank": graph[donor][partners[donor]]["rank"],
        "donor_lower_probability": "1/2",
        "donor_path_from_hub": path,
        "booked_edge_indices": route,
        "checked_donor_transfers": cases,
        "all_path_writes_hub_to_donor": flux,
    }


def arm_calibrations(collider, native):
    raw = (collider / CAMERA).read_bytes()
    camera = json.loads(raw)["nodes"]
    graph = records(camera)[0]
    sites, source = archived_launch(graph, camera) if native else (SITES, {})
    entries = {row[0]: row for row in camera if row[0] in sites}
    tree = nx.bfs_tree(graph, sites[0], sort_neighbors=sorted)
    assert all(tree.has_edge(sites[a], sites[b]) for a, b in EDGES)
    ranks = []
    for a, b in EDGES:
        left, right = entries[sites[a]], entries[sites[b]]
        i, j = left[4].index(right[0]), right[4].index(left[0])
        assert left[5][i] == j and right[5][j] == i and left[7][i] == right[7][j]
        assert left[8][i] == -right[8][j]
        ranks.append([left[7][i], left[6][i], right[6][j], left[3][i], right[3][j]])
    distance = nx.single_source_shortest_path_length(tree, sites[0])
    positive = [
        x
        for x in sorted(distance, key=lambda x: (distance[x], x))
        if graph.nodes[x]["q"] == 1
    ]
    roots = {v: [] for v in sites[1:]}
    for x in positive:
        path = nx.shortest_path(tree, sites[0], x)
        end = next(k for k in reversed(path) if k in sites)
        roots[end].append(x)
        if all(len(p) >= 2 for p in roots.values()):
            break
    symmetric = [x for positions in roots.values() for x in positions[:2]]
    info = {
        "archive_camera_sha256": sha256(raw).hexdigest(),
        "manifests": RUNS,
        **source,
        "core_H_Ai_Ao_Bi_Bo_Ci_Co": sites,
        "ordered_core_edges": EDGES,
        "rank_receipts_and_ports": ranks,
        "archived_opening": [graph.nodes[x]["opening"] for x in sites],
        "arm_preparation_before_donor": [0 if native else 5, 6, 0, 6, 0, 6, 0],
    }
    layouts = {"nearest": positive[:12]}
    if not native:
        assert len(set(symmetric)) == 12
        layouts["balanced"] = symmetric
    for name, reference in layouts.items():
        paths = [nx.shortest_path(tree, sites[0], x) for x in reference]
        counts = [sum(sites[b] in path for path in paths) for _, b in EDGES]
        if not native:
            assert counts == (
                [5, 3, 4, 0, 3, 2] if name == "nearest" else [4, 2, 4, 2, 4, 2]
            )
        info[name] = {
            "positive_reference_paths": paths,
            "distal_positive_thirds": counts,
        }
    return info


def release_matrix(counts):
    first = WORDS[0]
    arms = []
    for i, (_, b) in enumerate(EDGES):
        distal = [b, b + 1] if b % 2 else [b]
        arms.append(3 * sum(first[x] == DOWN for x in distal) - counts[i])
    words, h = generator(EDGES, first, arms)
    assert words == WORDS
    # Independent cut calculation and a direct permutation matrix.
    check = sum(9 * (IDENTITY - exchange_map(WORDS, a, b)) for a, b in EDGES)
    shifts = []
    for w in WORDS:
        fields = []
        for a, b in ARMS:
            fields.extend(
                [3 * int(w[a] == DOWN) + 3 * int(w[b] == DOWN), 3 * int(w[b] == DOWN)]
            )
        shifts.append(
            sum((q - ref) ** 2 for q, ref in zip(fields, counts, strict=True))
        )
    assert np.array_equal(h, check + np.diag(shifts))
    return h


def largest_invariant(h, columns):
    # C has orthogonal columns of square lengths 96 or 192. Projection P =
    # C(C^T C)^{-1}C^T. Loss first occurs through (I-P)HC. Stack this map
    # after the successive retained steps until a stationary kernel is reached.
    operator, c = sp.Matrix(h), sp.Matrix(columns)
    compression = (c.T * c).inv() * c.T * operator * c
    leakage = operator * c - c * compression
    test = leakage
    for _ in range(c.cols):
        stacked = test.col_join(test * compression)
        if stacked.rank() == test.rank():
            break
        test = stacked
    return c.cols - test.rank()


def release(initial, columns, tags, h, printed=False):
    # h contains 18 times the exchange operator and E^2. For the printed
    # unit use 36 times the exchange operator plus E^2, retaining integrality.
    scale = 2 if printed else 1
    if printed:
        h = h + sum(9 * (IDENTITY - exchange_map(WORDS, a, b)) for a, b in EDGES)
    normed = columns / np.sqrt(np.diag(columns.T @ columns))
    observed = []
    for t in (1 / 3, 1.0):
        stage = propagate(h, initial / np.sqrt(8), t / scale)
        arrivals = abs(normed.T @ stage) ** 2
        only_flags = [np.linalg.norm(flag @ stage / 8) ** 2 for flag in tags]
        assert np.all(
            np.array(only_flags) + 1e-12 >= arrivals.reshape(3, 2).sum(axis=1)
        )
        free = expm(-1j * t * h / (18 * scale))
        transfer = abs(normed.T @ free @ normed) ** 2
        observed.append(
            {
                "exposure": round(t, 12),
                "from_three_singlets_arm_flags_only": np.round(only_flags, 12).tolist(),
                "from_three_singlets_flags_and_weak_doublet": np.round(
                    arrivals, 12
                ).tolist(),
                "prepared_code_transition_rows_out_columns_in": np.round(
                    transfer, 12
                ).tolist(),
                "lost_from_six_code_columns": np.round(
                    1 - np.sum(transfer, axis=0), 12
                ).tolist(),
            }
        )
    return {
        "electric_denominator": 18 * scale,
        "invariant_dimension_inside_six": largest_invariant(h, columns),
        "invariant_dimension_each_pair": [
            largest_invariant(h, columns[:, j : j + 2]) for j in (0, 2, 4)
        ],
        "terminal_readings": observed,
    }


def experiment(collider):
    initial, columns, tags = candidates()
    info = arm_calibrations(collider, False)
    actual = arm_calibrations(collider, True)
    actual["release"] = release(
        initial,
        columns,
        tags,
        release_matrix(actual["nearest"]["distal_positive_thirds"]),
    )
    actual["c4"] = release(
        initial,
        columns,
        tags,
        release_matrix(actual["nearest"]["distal_positive_thirds"]),
        True,
    )
    counts = rank_by_flags(WORDS, ARMS)
    assert sorted(counts.values()) == [1, 1, 1, 1, 2, 2, 2, 4]
    return {
        **info,
        "archived_three_births": actual,
        "single_lowering_nullity_by_arm_order": counts,
        "basis_order": ["A+", "A-", "B+", "B-", "C+", "C-"],
        "order_five_test": symmetry_bound(WORDS, columns),
        "charged_words": WORDS,
        "integer_columns": columns.tolist(),
        "squared_norms": [96, 192] * 3,
        "order_launch_acceptance": "9/16",
        "normalized_order_overlap": "-1/3",
        "coherent_bright_and_dark_accepted": ["3/16", "3/8"],
        "release": {
            name: release(
                initial,
                columns,
                tags,
                release_matrix(info[name]["distal_positive_thirds"]),
            )
            for name in ("nearest", "balanced")
        },
        "c4": {
            name: release(
                initial,
                columns,
                tags,
                release_matrix(info[name]["distal_positive_thirds"]),
                True,
            )
            for name in ("nearest", "balanced")
        },
        "scope": "Fresh preparations. The first layout adds an arm and a lower to a five-site path. The other repeats three recorded strict births and uses a donor. The two exchange orders require a separate spatial test.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(experiment(args.collider), indent=2) + "\n"
    if args.verify:
        assert (HERE / "seven.json").read_text() == raw
        print(
            "Verified the three arm pairs, weak multiplicities and released commands."
        )
    else:
        print(raw, end="")
