"""One integer Gauss reference per apparatus, with no pair-action term in the work."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess

import networkx as nx

from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records

HERE = Path(__file__).resolve().parent
WORDS = list(combinations(range(9), 4))
GENERATORS = [
    (i, j) for a in ((0, 1, 2, 3, 4), (5, 6, 7, 8, 4)) for i, j in zip(a, a[1:])
]

# Each arm lists its stem, then two rows in this order:
# path from the distributor to its fork, two weak tips, their optional positive neighbours.
# A final row lists positives joined to the unused root port.
LEFT = (
    (1569394669, 1569394671),
    (1569394668, 1569394657, 1569394662, 1569394466, 1569394473),
    (1569394670, 1569394658, 1569394665, 1569394577, 1569394582),
)
RIGHT = (
    (1569394682, 1569394683),
    (1569394680, 1569394632, 1569394635, 1569394633, 1569394634),
    (1569394681, 1569394686, 1569394687, 1569394684, 1569394685),
)
EXAMPLES = {
    "central": (1569394661, (1, 3), LEFT, RIGHT, ()),
    "held": (
        1569394661,
        (1, 3),
        LEFT,
        (
            RIGHT[0],
            RIGHT[1] + (1569394454, 1569394637),
            RIGHT[2] + (1569394673, 1569394677),
        ),
        (1569394663, 1569394660),
    ),
    "two_three": (
        1569394669,
        (2, 3),
        (
            (1569394661,),
            (1569394663, 1569394662, 1569394473, 1569394668, 1569394475, 1569394657),
            (1569394682, 1569394683, 1569394680, 1569394681, 1569394632, 1569394686),
        ),
        (
            (1569394666, 1569394677),
            (1569394679, 1569394676, 1569394664, 1569394580, 1569394667),
            (1569394685, 1569394687, 1569394684, 1569394673, 1569394678),
        ),
        (1569394671,),
    ),
    "one_two": (
        1569394670,
        (1, 2),
        (
            (1569394665, 1569394582),
            (1569394583, 1569394580, 1569394581, 1569394612, 1569394589),
            (1569394588, 1569394577, 1569394591, 1569394579, 1569394590),
        ),
        (
            (1569394671,),
            (1569394668, 1569394662, 1569394473, 1569394663, 1569394475, 1569394660),
            (1569394669, 1569394666, 1569394667, 1569394677, 1569394664, 1569394679),
        ),
        (1569394658, 1569394659),
    ),
}


def survey(collider, archive):
    data = (collider / CAMERA).read_bytes()
    rows = json.loads(data)["nodes"]
    if archive:
        local_rows(archive, rows)
    graph = records(rows)[0]
    source = {
        "release": "20261203-electric-seams-v1",
        "manifests": RUNS,
        "camera_sha256": sha256(data).hexdigest(),
        "owners": len(rows),
    }
    return graph, {x[0]: x for x in rows}, source


def layout(graph, rows, name):
    root, lengths, left, right, spur = EXAMPLES[name]
    tree = nx.DiGraph()
    sites, positives, pairs, transfers = [], [], [], []
    for d, (stem, first, second) in zip(lengths, (left, right), strict=True):
        if sites:
            sites.append(root)
        nx.add_path(tree, [root, *stem])
        # Stem and fork charges are fixed for all 126 words.
        if d == 1:
            positives.append(stem[-1])
        if d == 3 and name != "held":
            positives.extend(stem)
        for leg in [first, second]:
            trunk, leaves, tips = leg[:d], leg[d : d + 2], leg[d + 2 :]
            nx.add_path(tree, [stem[-1], *trunk])
            tree.add_edges_from((trunk[-1], leaf) for leaf in leaves)
            if tips:
                tree.add_edges_from(zip(leaves, tips, strict=True))
            sites.extend(leaves)
            positives.extend(tips)
            positives.extend(
                trunk if d == 3 and name != "held" else [trunk[0 if d < 3 else 1]]
            )
            # Authorize one strict birth at each fork, then move its second product.
            pairs.append((trunk[-1], leaves[0]))
            transfers.append((trunk[-1], leaves[1]))
    if spur:
        nx.add_path(tree, [root, *spur])
        positives.extend(spur)
    assert nx.is_arborescence(tree) and tree.in_degree(root) == 0
    assert len(set(positives)) == 15 and not set(positives).intersection(sites)
    assert len(set(sites)) == 9 and sites[4] == root
    assert all(graph.has_edge(a, b) for a, b in tree.edges)
    exterior = [left[1][-2], left[1][-1], left[2][-2]]
    assert set(exterior) <= set(positives)
    inside = sorted(set(tree) - set(exterior))
    assert nx.is_connected(tree.subgraph(inside).to_undirected())
    # Keep every registered contact touching the prepared aperture.
    contacts = {}
    for x in tree:
        for i, (y, rank) in enumerate(zip(rows[x][4], rows[x][7], strict=True)):
            if not rank:
                continue
            j = rows[x][5][i]
            assert y in rows and rows[y][4][j] == x and rows[y][5][j] == i
            assert rows[y][7][j] == rank and rows[x][8][i] == -rows[y][8][j]
            contacts[tuple(sorted((x, y)))] = rank
    stocks = dict.fromkeys({x for e in contacts for x in e}, 4)
    for j, x in enumerate([p for p in positives if p not in exterior] + exterior):
        stocks[x] = 1 + j % 3
    stocks[root] = 5
    opening = dict(stocks)
    for (fork, a), (_, b) in zip(pairs, transfers, strict=True):
        opening[b], opening[fork], opening[a] = opening[fork], 6, 0
    births = sorted([contacts[tuple(sorted(e))], *sorted(e)] for e in pairs)
    tree_edges = list(nx.bfs_edges(tree, root))
    plain = tree.to_undirected()
    routes = [nx.shortest_path(plain, sites[i], sites[j]) for i, j in GENERATORS]
    control = [RIGHT[0][0], root, LEFT[0][0]] if name == "central" else []
    if control:
        assert stocks[control[0]] in (1, 2, 3)
        assert stocks[control[2]] == 4
    return dict(
        lengths=lengths,
        stem_lengths=[len(left[0]), len(right[0])],
        root=root,
        root_camera_radius=rows[root][1],
        sites=sites,
        owners=len(tree),
        inside=inside,
        exterior=exterior,
        fixed_positive_thirds=positives,
        tree=tree_edges,
        archived_openings=[[x, graph.nodes[x]["opening"]] for x in sorted(tree)],
        initial=sorted(opening.items()),
        template=sorted(stocks.items()),
        contacts=sorted([rank, *e] for e, rank in contacts.items()),
        births=births,
        transfers=transfers,
        routes=routes,
        changed_reference=control,
    )


def predicted(layout, alternative=False):
    # Direct subtree count independent of the signed LDC exchange sequence.
    pos = set(layout["fixed_positive_thirds"])
    if alternative:
        a, _, b = layout["changed_reference"]
        pos = pos - {a} | {b}
    child = nx.DiGraph(layout["tree"])
    edges = []
    for a, b in layout["tree"]:
        part = nx.descendants(child, b) | {b}
        distal = [i for i, x in enumerate(layout["sites"]) if x in part]
        edges.append([a, b, len(pos & part), distal])
    costs = [
        sum(
            (3 * sum(i not in w for i in distal) - offset) ** 2
            for _, _, offset, distal in edges
        )
        for w in WORDS
    ]
    return edges, costs


def native(collider, setup):
    inputs = dict(layout=setup, words=WORDS, generators=GENERATORS)
    raw = json.loads(
        subprocess.check_output(
            ["node", HERE / "columns.mjs", collider], input=json.dumps(inputs).encode()
        )
    )
    common = json.loads(
        (HERE.parent / "independent_energy/seven_relay.json").read_text()
    )
    for digest in ["wasm_sha256", "reader_sha256"]:
        assert raw[digest] == common["collider"][digest]
    assert all(
        raw["permutations"][k]
        == [
            WORDS.index(tuple(sorted(j if a == i else i if a == j else a for a in w)))
            for w in WORDS
        ]
        for k, (i, j) in enumerate(GENERATORS)
    )
    return raw
