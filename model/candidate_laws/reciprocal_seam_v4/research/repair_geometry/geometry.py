"""Read the two strict edges, the intrinsic centre and the enrolled priorities."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from struct import unpack_from

import networkx as nx

from ...source import MANIFEST
from ...dynamics import _layers
from ..tie_code.study import camera as c
from ..free_records.box import cli

BASE = Path(__file__).with_name("contacts.json")


def ranks(owners, rows, mounted):
    # The prior catalogue audit pins all bytes of this bounded window.
    saved = json.loads(c.camera.TARGET.read_text())
    src = saved["native"]
    low, high = src["first_and_last_storage_row"]
    digest = src["native_window_sha256"]["rows.u8"]
    if mounted:
        path = MANIFEST.parent.parent / saved["run"] / "material" / "rows.u8"
        with path.open("rb") as data:
            data.seek(48 * low)
            raw = data.read(48 * (high - low + 1))
        assert sha256(raw).hexdigest() == digest
        table = {
            str(i): list(unpack_from("<3H", raw, 48 * (i - low) + 8)) for i in rows
        }
    else:
        table = json.loads(BASE.read_text())["ranks_by_slot"]
    assert set(map(int, table)) == set(rows)
    return dict(window=digest, ranks_by_slot=table)


def charts(mounted=False):
    owners = c.camera.load_camera()
    panel, pairs = c.camera.scan(owners)
    saved = json.loads(c.camera.TARGET.read_text())
    if mounted:
        panel["native"] = c.camera.native(
            MANIFEST.parent.parent, owners, pairs, panel["witnesses"]
        )
    else:
        panel["native"] = saved["native"]
    assert json.loads(json.dumps(panel)) == saved
    graph = c.inventory(owners)
    rows = sorted(
        {
            i
            for w in panel["witnesses"]
            for i in sum(w["groups_weak_first"], ()) + (w["probe"],)
        }
    )
    info = ranks(owners, rows, mounted)
    layouts = []
    for w in panel["witnesses"]:
        sites = list(sum(w["groups_weak_first"], ())) + [w["probe"]]
        tree = nx.relabel_nodes(
            graph.subgraph(sites), {s: i for i, s in enumerate(sites)}
        )
        assert nx.is_tree(tree) and tree.degree(9) == 1
        nine = tree.subgraph(range(9))
        (centre,) = nx.center(nine)
        hops = nx.single_source_shortest_path_length(nine, centre)
        distances = [hops[i] for i in range(9)]

        def rank(i, j):
            a, b = sites[i], sites[j]
            return info["ranks_by_slot"][str(a)][owners[a].peers.index(b)]

        edges = [(i, j) for i, j in combinations(range(10), 2) if tree.has_edge(i, j)]
        edges.sort(key=lambda t: rank(*t))
        pr = [rank(i, j) for i, j in edges]
        assert all(rank(i, j) == rank(j, i) > 0 for i, j in edges)
        assert len(set(pr)) == 9
        strict = [
            sorted([sites.index(i), sites.index(j)]) for i, j in w["strict_links"]
        ]
        blocks = nx.Graph(
            (i // 3, j // 3) for i, j in edges if i // 3 != j // 3 and j < 9
        )
        assert nx.is_tree(blocks)
        companion = next(i for i, j in strict if j == 9)
        inside = next((i // 3, j // 3) for i, j in strict if j != 9)
        assert blocks.has_edge(*inside) and blocks.degree(companion // 3) == 1
        assert centre // 3 == nx.center(blocks)[0]
        layouts.append(
            dict(
                sites=sites,
                keys=[owners[i].key for i in sites],
                strict=strict,
                companion_group=companion // 3,
                centre=centre,
                distances=distances,
                edges=[list(e) for e in edges],
                priorities=pr,
                layers=[list(m) for m in _layers(edges)],
                colours=[owners[i].colour for i in sites],
                settled=[owners[i].settled for i in sites],
            )
        )
    return (
        owners,
        panel,
        dict(
            manifest_sha256=panel["manifest_sha256"],
            footprints=[x["component_id"] for x in saved["native"]["catalogue_seams"]],
            **info,
            layouts=layouts,
        ),
    )


def read(mounted=False):
    return charts(mounted)[2]


if __name__ == "__main__":
    cli(read, BASE)
