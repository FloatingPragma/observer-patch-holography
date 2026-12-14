"""A Level 3 source for the experimental joint step, in oriented electric thirds.

The archive selects the five stocks and the contact, not the background field.
The supplied experiment retains only this neutral cluster on observer 0's full
enrolled field chart. The lower is on the smaller address before exchange.
"""

from itertools import pairwise
import json

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from ....reciprocal_seam.runs.replay import verify_electric_sphere
from ...source import MANIFEST, RELEASE, RUNS, digest
from .first import J, repair_terms, source

LEVEL = 3
PIN = "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135"
ARCHIVE = "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130"
ELECTRIC = "232b8adbd9b1aac8d497e4462799ffc944527d787fea9af06c4c81ad02ed8dcb"
LINK = (84, 87)
COLOURS = (116, 344, 119)


def archive(mounted):
    runs = json.loads((RUNS / "manifest.json").read_bytes())
    row = next(
        x for x in runs["runs"] if x["level"] == LEVEL and x["seed"] == source.SEED
    )
    path = RUNS / row["archive"]
    if (
        runs["release"] != RELEASE
        or digest(path) != ARCHIVE
        or row["archive_sha256"] != ARCHIVE
    ):
        raise ValueError("Wrong registered Level 3 input")
    if mounted:
        root = MANIFEST.parents[1] / "level3"
        if digest(root / "manifest.json") != PIN or digest(root / path.name) != ARCHIVE:
            raise ValueError("Mounted Level 3 input differs")
        live = json.loads((root / "manifest.json").read_bytes())
        assert live["release"] == RELEASE and live["seed"] == source.SEED
        assert live["files"]["level3/" + path.name]["sha256"] == ARCHIVE
        assert live["electric_sha256"] == ELECTRIC
    with np.load(path, allow_pickle=False) as a:
        assert (
            verify_electric_sphere(a)
            == ELECTRIC
            == row["native_provenance"]["electric_sha256"]
        )
        return a["primary_rows"], a["electric"]


def select(chart, graph, reverse, raw, electric):
    """First live strict seam with a compact three-colour neutralization."""
    strict = raw[:, 4:7] >> 4 == 1
    depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    net = nx.Graph(chart.seams)
    for a, b in sorted(chart.seams):
        seam = chart.index[a, b]
        i = int(np.flatnonzero(graph[a] == b).item())
        j = int(reverse[a, i])
        if not strict[a, i] or chart.bridge(seam):
            continue
        assert strict[b, j] and graph[b, j] == a and depth[a, i] == depth[b, j] > 0
        if tuple(electric[[a, b], 6]) != (-3, 0):
            continue
        # Only use enrolled routes avoiding the partner, at most two links.
        graph0 = nx.restricted_view(net, [b], [])
        paths = nx.single_source_shortest_path(graph0, a, cutoff=2)
        colours = sorted(
            (x for x in paths if raw[x, 1] == 1 and electric[x, 6] == 1),
            key=lambda x: (len(paths[x]), x),
        )
        if len(colours) >= 3 and len(paths[colours[1]]) == 2:
            assert raw[[a, b], :2].tolist() == [[2, 1], [0, 1]]
            assert electric[a, i] == electric[b, j] == 0
            return (a, b), [paths[x][::-1] for x in colours[:3]], int(depth[a, i])
    raise ValueError("No matching strict contact")


def field(chart, paths):
    """Minimum squared norm among all means with these prescribed outward sums."""
    net = nx.Graph(chart.seams)
    start = np.zeros(len(chart.seams), dtype=int)
    for route in paths:
        for a, b in pairwise(route):
            start[chart.index[min(a, b), max(a, b)]] += 1 if a < b else -1
    assert start[chart.index[LINK]] == 0
    assert {i: q for i, q in chart.divergence(start.tolist()).items() if q} == {
        LINK[0]: -3,
        **dict.fromkeys(COLOURS, 1),
    }
    # D has one +1 at the lower address and one -1 at the higher per row.
    d = -nx.incidence_matrix(
        net, list(chart.owners), list(chart.seams), oriented=True
    ).T
    assert chart.owners[0] == 0 and nx.is_connected(net)
    reduced = d.tocsr()[:, 1:]
    potential = spsolve((reduced.T @ reduced).tocsc(), reduced.T @ start)
    mean = reduced @ potential
    assert max(abs(d.T @ (mean - start))) < 1e-11
    assert (
        max(abs(sum(mean[i] * s for i, s in col.items())) for col in chart.curl) < 1e-11
    )
    return mean


def build(mounted):
    raw, electric = archive(mounted)
    wiring = source.archive(LEVEL)
    name = f"level3-seed{source.SEED}"
    chart = source.sphere_chart(name, "registered", *wiring)
    assert (
        len(chart.owners),
        len(chart.seams),
        chart.faces,
        chart.bridges,
    ) == source.COLLIDER[name]
    link, paths, priority = select(chart, *wiring[:2], raw, electric)
    assert link == LINK and tuple(x[0] for x in paths) == COLOURS
    seam = chart.index[link]
    assert not chart.bridge(seam) and len(set(f for f, _ in chart.sides[seam])) == 2
    # The shifted companion word starts with the same transverse displacement
    # plus its actual +3 contact write. Do not project away that write.
    assert J == 3 and {(t.left, t.right, t.flux) for t in repair_terms(6, 0)} == {
        (5, 4, 0),
        (4, 5, 3),
    }
    mean = field(chart, paths)
    record = dict(
        release=RELEASE,
        level=LEVEL,
        seed=source.SEED,
        manifest_sha256=PIN,
        archive_sha256=ARCHIVE,
        electric_sha256=ELECTRIC,
        owners=len(chart.owners),
        seams=len(chart.seams),
        faces=chart.faces,
        bridges=chart.bridges,
        link=list(link),
        seam=seam,
        priority=priority,
        sides=[list(y) for y in chart.sides[seam]],
        colours=list(COLOURS),
        paths=paths,
        link_mean=round(float(mean[seam]), 12),
        square=round(float(mean @ mean), 12),
    )
    return chart, link, mean, record


def prepare(mounted=False):
    """Registered chart, oriented strict contact and unshifted gradient mean."""
    return build(mounted)[:3]


def read(mounted=False):
    return build(mounted)[3]
