"""Line visibility, every circle launch, two existing camera trees."""

import json
import numpy as np
from ...runner import check
from . import release, line, camera
from .law import build, Record


def test_one_contact():
    r = line.run()
    check(r, json.loads(line.OUT.read_text()))
    for x in r["trials"]:
        H = line.cell(x["circulation"])
        z = np.array([1.0, 0.0, -np.sqrt(2)])
        np.testing.assert_allclose(H @ z, x["circulation"] ** 2 / 108 * z, atol=1e-13)
        assert x["ground_gaps"][0] < 0.064 and x["bright_gap"] > 1.5
    assert max(r["trials"][0]["phase_control"]) == 0
    assert max(r["trials"][1]["phase_control"]) > 0.9


def test_arc_swaps():
    edges = release.EDGES
    words, _, _, _ = build(release.initial(0), edges, 12)
    for w in words:
        if 6 in w.tags:
            continue
        for other in (True, False):
            z = release.terminal_swap(w, edges, other)
            assert release.terminal_swap(z, edges, other) == w
            assert z.exterior(edges) == w.exterior(edges)
            assert z.collars == w.collars


def test_six():
    r = release.run()
    check(r, json.loads(release.OUT.read_text()))
    assert r["norm_bound"] < 1e-24
    for case in r["six"]:
        assert 0.36 < case["stops"][2]["odd"] < 0.38
        assert 0.68 < case["stops"][2]["odd_short"] < 0.70
        small = release.trial(case["circulation"], radius=48, stops=(0, 1, 2, 3))
        for x, y in zip(small["stops"], case["stops"][:4], strict=True):
            assert max(abs(x[k] - y[k]) for k in x) < 2e-9


def test_native_seeds():
    saved = json.loads(camera.OUT.read_text())
    for (pin, sites, edges, v), entry in zip(
        camera.preparations(), saved["layouts"], strict=True
    ):
        assert saved["manifest_sha256"] == pin
        assert list(v.tags) == entry["tags"] and sites == entry["sites"]
        assert 2 not in v.tags and list(v.field) == entry["field"]
        subset, _, _, _ = build(v, edges, 8)
        assert not any(2 in w.tags for w in subset)
        assert all(
            row["three_groups"] <= row["both_open"] < 0.09 for row in entry["stops"]
        )
        # Both openings immediately visible on separate sectors, before any selection.
        assert isinstance(v, Record) and entry["stops"][2]["three_groups"] > 0.03
