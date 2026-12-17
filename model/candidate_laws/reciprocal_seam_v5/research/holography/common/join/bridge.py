"""Join the 1104 single-tag experiment to seven counted histories and an order witness."""

import json
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np

from ...cycle import chart, panel
from ...receivers import glue, stream
from ..field import check, solo
from . import placement

HERE = Path(__file__).resolve().parent
H = HERE.parents[1]
DIAMONDS = "b62e2b0771646b6194c7f30272915421b31abbff63d58ca6efab4f8e16dbc012"
HELD = "8cc3b409d7ea8540830ac769b526a70496cf3ed1cb67f0bf56c478cd02fa69ed"


def inputs():
    bank, _, points, links = panel.load()
    sites = bank["sites"]
    a = panel.read(H / "diamonds/certificate.json", DIAMONDS)
    reg = panel.read(H / "receivers/central.json", panel.CENTRAL)
    assert (
        a["manifest_sha256"] == stream.PIN
        and a["joined_sha256"] == reg["joined_sha256"]
    )
    assert tuple(a["receivers"]) == stream.PANEL == placement.KEYS[:7]
    _, D, hist = stream.inputs()
    assert [hist[k]["productive_ticks"] for k in stream.PANEL] == a["stops"]
    homes = {x["key"]: x["versions"] for x, _ in reg["report"]}
    for key, row in zip(stream.PANEL, D.tolist(), strict=True):
        if key in homes:
            assert homes[key] == row
        homes[key] = row
    x = a["source_readings"][0]
    assert x["key"] == placement.X
    homes[x["key"]] = x["versions"]
    arrivals = [homes[k] for k in placement.KEYS]
    field_rows = [placement.KEYS.index(k + panel.BASE) for k in sites]
    assert sorted(field_rows) == [0, 1, 2, 3, *range(8, 19)]
    return bank, points, panel.measured(bank, links), arrivals, a["stops"], field_rows


def pullback(bank, points, dist, arrivals, field_rows):
    sites = bank["sites"]
    xyz = np.asarray(bank["integer_charts"])
    assert len(xyz) == 16 and sorted(
        tuple(map(tuple, x)) for x in xyz.tolist()
    ) == sorted(panel.placements(sites, dist))
    assert np.all(abs(xyz[:, :, None] - xyz[:, None]).sum(axis=3) == dist)
    eu = ((xyz[:, :, None] - xyz[:, None]) ** 2).sum(axis=3)
    variable = int(np.count_nonzero(np.ptp(eu, axis=0)) // 2)
    # Every echo chart uses the same four positions for this clock obstruction.
    k = [sites.index(i) for i in [1118, 1119, 1113, 1115]]
    assert np.all(xyz[:, k] == [[0, 0, 0], [1, 0, 0], [0, 0, 1], [0, 1, 1]])
    assert arrivals[field_rows[k[-1]]][2:4] == [3, 1]
    assert arrivals[0][2] == 1
    back = 0
    for placement_xyz in xyz:
        table = panel.swap_table(list(points.values()), placement_xyz)
        for j, anchor in enumerate(glue.ORIGINS):
            home = np.array(panel.patch(table, chart.position(anchor, chart.ROBUST)))
            for i, location in zip(field_rows, placement_xyz, strict=True):
                relative = location * panel.UNIT - home
                row = chart.recover(panel.patch(table, relative + home), chart.ROBUST)
                counts = np.max(abs(glue.ORIGINS - row), axis=1)
                assert (
                    counts.tolist() == arrivals[i] and int(counts[j]) == arrivals[i][j]
                )
                back += 1
    return {
        "placements": len(xyz),
        "relative_roundtrips": back,
        "constant_euclidean_pairs": 105 - variable,
        "varying_euclidean_pairs": variable,
    }


def cuts(sites, p, err, q):
    readings = {}
    for n, (title, tree) in enumerate(zip(check.TITLES, check.trees(), strict=True)):
        assert sites == tree[0]
        g = nx.Graph([(sites[i], sites[j]) for _, i, j in tree[1]])
        root = check.LEAF
        page = []
        for a, b in nx.bfs_edges(g, root):
            t = g.copy()
            t.remove_edge(a, b)
            branch = nx.node_connected_component(t, b)
            assert root not in branch
            ix = [30 * n + i for i, k in enumerate(sites) if k in branch]
            v, e, w = (float(y[ix].sum()) for y in (p, err, q))
            assert v > e and abs(v - w) < e
            page.append([a, b, round(v, 9), round(e, 9), round(w, 9)])
        assert len(page) == 14
        readings[title] = page
    return readings


def moment(xyz, p, err):
    axis = [1, 3, -2]
    projection = xyz @ axis
    predicted = projection @ p[:15]
    radius = abs(projection) @ err[:15]
    separation = min(
        abs(predicted[i] - predicted[j]) - radius[i] - radius[j]
        for i, j in combinations(range(len(xyz)), 2)
    )
    assert separation > 0.0058
    return {
        "prospective_axis": axis,
        "centre": predicted.round(9).tolist(),
        "radius": radius.round(9).tolist(),
        "minimum_gap": round(float(separation), 9),
    }


def compare():
    bank, points, d, a, stops, field_rows = inputs()
    order = placement.verify(a, stops)
    balls = placement.witnesses(a, field_rows)
    charts = pullback(bank, points, d, a, field_rows)
    held = panel.read(check.HERE / "solo_held.json", HELD)
    assert held["manifest"] == stream.PIN
    assert solo.assess() == solo.read("solo_results")
    forecast = solo.read("solo_forecast")
    assert solo.predict() == forecast
    data = forecast["1104"]
    loc = held["keys"].index("leaf")
    p = np.asarray(data["values"])[loc]
    err = np.asarray(data["bound"]) + 2e-9
    q = np.array(held["None"])[loc] / held["trials"]
    return dict(
        manifest=stream.PIN,
        order_source=DIAMONDS,
        central=panel.CENTRAL,
        echo=panel.SURVEY,
        held=HELD,
        forecast=held["forecast"],
        order=order,
        private_balls=balls,
        charts=charts,
        sites=bank["sites"],
        complete_register_at=[max(a[i][j] for i in field_rows) for j in range(7)],
        last_arrivals=[
            [
                bank["sites"][k]
                for k, i in enumerate(field_rows)
                if a[i][j] == max(a[l][j] for l in field_rows)
            ]
            for j in range(7)
        ],
        outward_probability=cuts(bank["sites"], p, err, q),
        **moment(np.array(bank["integer_charts"]), p, err),
    )


if __name__ == "__main__":
    answer = compare()
    (HERE / "proof.json").write_text(json.dumps(answer, indent=2) + "\n")
    print(
        answer["order"]["events"],
        answer["private_balls"],
        answer["charts"],
        answer["minimum_gap"],
    )
