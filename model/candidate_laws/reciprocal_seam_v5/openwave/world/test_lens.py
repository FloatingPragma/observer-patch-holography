"""Check contact distances, all supported reports and a changed detector stop."""

import json
from collections import Counter
from pathlib import Path

import networkx as nx
import pytest

from . import lens

LENS = {790, 796, 1106, 1112, 1113, 1114, 1115, 1117, 1118, 1119}


def test_only_one_radial_comparison_in_search():
    out = lens.report()
    saved = json.loads(Path(lens.__file__).with_name("lens.json").read_bytes())
    for key in ("hit_if_ready", "hits_per_guarded_start"):
        assert out.pop(key) == pytest.approx(saved.pop(key), abs=1e-13, rel=0)
    assert out == saved
    assert out["connected"] == 1497 and out["connected_radii_sets"] == 55
    assert out["radii_sets"] == 58 and out["load_profiles"] == 54
    assert out["counts"] == {
        "inside": [7, 17, 15, 14],
        "outside": [0] * 4,
        "both": [5, 11, 15, 11],
    }
    [entry] = out["matches"]
    assert entry["origins"] == [["1112", 4], ["1114", 4], ["1115", 3]]
    assert entry["contact"] == 10 and entry["rule"] == "both"
    assert entry["homes"] == sorted(LENS) and (entry["without"], entry["with"]) == (
        3,
        2,
    )
    assert out["C_calibrations"] == 5
    assert out["boundary_trit_mass"] == [[2, 2, 1024], [3, 0, 1536], [3, 1, 1536]]
    assert out["trit_late_mass"] == [
        [0, 0, 1536],
        [1, 0, 1536],
        [2, 0, 512],
        [2, 1, 512],
    ]


def test_three_independent_centres_and_same_crossing_records():
    panel, data, _, _ = lens.local.register()
    names, edges, _ = panel
    walk = nx.Graph([(names[i], names[j]) for i, j in edges])
    for n, row in zip(names, lens.distances(names), strict=True):
        assert dict(
            zip(names, row, strict=True)
        ) == nx.single_source_shortest_path_length(walk, n)
    assert (
        set(nx.ego_graph(walk, 1115, 3))
        == set(nx.ego_graph(walk, 1112, 4))
        == set(nx.ego_graph(walk, 1114, 4))
        == LENS
    )
    assert set(nx.ego_graph(walk, 1118, 3)) == set(names)
    cuts = [
        k for k, (i, j) in enumerate(edges) if (names[i] in LENS) != (names[j] in LENS)
    ]
    assert cuts == [5, 6, 9]
    classes = Counter()
    failures = 0
    for (f, m, t), w in data.items():
        if f[4] != 3:
            continue
        x, y, z = [int(m[k][0] == 1) for k in (6, 9, 10)]
        assert (m[5], m[6][1], m[9][1], m[10][1]) == ((2, 1), 2, 1, 1)
        assert x + y + z == 1
        assert z == int(sum(m[k].count(1) for k in cuts) == 2)
        classes[x, y, z] += w
        if z and t[names.index(1119)] == 2:
            failures += w
    assert classes == {(1, 0, 0): 2048, (0, 1, 0): 1024, (0, 0, 1): 1024}
    assert failures == 512


def test_equal_field_control_rules_out_weights_from_projected_length():
    panel, data, _, _ = lens.local.register()
    names, edges, _ = panel
    word = {4: 3, 11: -3, 15: -3}
    readings = []
    for (f, m, _), w in data.items():
        if {i: q for i, q in enumerate(f) if q} == word:
            assert m[10][1] == 1 and f[10] == 0
            readings.append((w, *(int(m[i][0] == 1) for i in (6, 9, 10))))
    assert sorted(readings) == [(8, 0, 0, 1), (8, 0, 1, 0), (8, 1, 0, 0)]
    _, views = lens.frames.frames()
    assert len(views) == 28
    for chart, _, view in views:
        d2 = []
        for k in (5, 6, 9):
            a, b = (view[lens.stress.BASE + names[i]] for i in edges[k])
            d2.append(sum((x - y) ** 2 for x, y in zip(a, b, strict=True)))
        assert d2 == ([12, 8, 0] if chart % 2 == 0 else [17, 13, 1])
        assert d2[1] != d2[2]
