"""Every connected three-triple interpretation allowed by the terminal records."""

import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..free_records.box import cli
from ..repair_geometry import camera
from ..repair_geometry.geometry import charts
from ..common_source.motion import COUNTS
from ..tie_code.study import Q


def placements(survey):
    # All ranges come from a response, without taking the input edge list.
    records = {(a, b): r for a, b, _, _, _, r in survey["records"]}
    graph = nx.Graph((i, j) for (i, j), r in records.items() if r == 1)
    assert nx.is_tree(graph) and len(records) == 90
    assert all(
        nx.shortest_path_length(graph, a, b) == r for (a, b), r in records.items()
    )
    layouts = []
    for leg in sorted(i for i in graph if graph.degree(i) == 1):
        g = graph.copy()
        g.remove_node(leg)
        cut = []
        for a, b in g.edges:
            z = g.copy()
            z.remove_edge(a, b)
            if len(nx.node_connected_component(z, a)) % 3 == 0:
                cut.append((a, b))
        part = g.copy()
        part.remove_edges_from(cut)
        triples = sorted(sorted(x) for x in nx.connected_components(part))
        if list(map(len, triples)) != [3] * 3:
            continue
        groups = []
        for a, b in cut:
            h = graph.copy()
            h.remove_edge(a, b)
            groups.append(sorted(set(h) - nx.node_connected_component(h, leg)))
        layouts.append(
            dict(
                peer=leg,
                triples=triples,
                centres=sorted(nx.center(g)),
                cut_sides=sorted(groups),
            )
        )
    return layouts


def detector(row, data, layouts):
    words = data[0]
    charges = np.array(Q)[words]
    weak = words > 3
    masks = []
    centres = []
    low = []
    for lay in layouts:
        m = weak[:, lay["peer"]] & (weak[:, lay["triples"]].sum(axis=2) == 1).all(
            axis=1
        )
        # Check the measured charge as well as the number of weak reports.
        m = m[:, None] & (words[:, lay["peer"], None] == [4, 5])
        masks.append(m)
        centres += [(m, charges[:, i, None] / 3) for i in lay["centres"]]
        price = np.min(
            [charges[:, part].sum(axis=1) ** 2 for part in lay["cut_sides"]], axis=0
        )
        assert (price[m.any(axis=1)] >= 1).all()
        low.append(int(price[m.any(axis=1)].min()))
    count = np.sum(masks, axis=0)
    (fixed,) = (
        m for layout, m in zip(layouts, masks, strict=True) if layout["peer"] == 9
    )
    smallest = np.minimum.reduce([np.where(m, c, 2) for m, c in centres])
    largest = np.maximum.reduce([np.where(m, c, -2) for m, c in centres])
    quantities = dict(
        fixed=fixed,
        any_match=count > 0,
        unique=count == 1,
        ambiguous=count > 1,
        absent=count == 0,
        centre_low=np.where(count, smallest, 0),
        centre_high=np.where(count, largest, 0),
    )

    def observe(weight):
        out = {}
        for j, name in enumerate(("N", "P")):
            out[name] = {
                k: float(weight[:, j] @ m[:, j]) for k, m in quantities.items()
            }
        return out

    return observe, low


def run(survey, row, owners, witness, old):
    assert row["keys"] == survey["owners"]
    layouts = placements(survey)
    data = camera.sector(row)
    observe, low = detector(row, data, layouts)
    x = camera.inputs(row, owners, witness, data)
    v = (x[:, ::2] + x[:, 1::2]) / np.sqrt(2)
    terms = list(camera.gates(row, data))
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)[:, None]
    readings = []
    for k in range(max(COUNTS) + 1):
        if k in COUNTS:
            p = abs(v) ** 2
            np.testing.assert_allclose(p.sum(axis=0), 1, atol=3e-12, rtol=0)
            record = observe(p)
            reference = old["readings"][len(readings)]
            assert reference["count"] == k
            for key, trial in record.items():
                assert (
                    abs(trial["fixed"] - reference[key]["matched_one_weak_each"])
                    < 1e-12
                )
            readings.append(dict(count=k, **record))
        if k < max(COUNTS):
            v *= phase
            for j in row["layers"][k % len(row["layers"])]:
                a, b, s = terms[j]
                v = a * v + (b * v)[s]
    return dict(
        owners=row["keys"],
        placements=layouts,
        minimum_square_by_placement=low,
        readings=readings,
        mixed=observe(np.ones(v.shape) / len(v)),
    )


def read(mounted=False):
    owners, panel, c = charts(mounted)
    echo = json.loads(Path(__file__).with_name("echo.json").read_bytes())
    baseline = json.loads(Path(camera.__file__).with_suffix(".json").read_bytes())
    assert (
        echo["camera_manifest"] == c["manifest_sha256"] == baseline["manifest_sha256"]
    )
    results = [
        run(s, row, owners, w, old)
        for s, row, w, old in zip(
            echo["layouts"],
            c["layouts"],
            panel["witnesses"],
            baseline["layouts"],
            strict=True,
        )
    ]
    return dict(manifest=c["manifest_sha256"], layouts=results)


if __name__ == "__main__":
    cli(read, __file__)
