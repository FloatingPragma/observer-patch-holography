"""Independent order checks with unweighted paths, squared distances and exact cuts."""

from fractions import Fraction as F
from itertools import combinations, pairwise
from math import sqrt

import networkx as nx
import numpy as np

from . import aligned, ends, ring, routes
from .test_motion import same, saved


def test_predicted_routes_and_lost_schedules():
    r, d = routes.read()
    _, patch = aligned.read()
    assert np.array_equal(patch["names"], d["name"])
    assert np.array_equal(patch["versions"], d["clock"])
    assert np.array_equal(patch["ports"], d["ports"])
    # The old mutual graph contains no information about the unilateral
    # offers on the ports outside it. They must be checked separately.
    _, _, offers, peers, _ = routes.original(d)
    assert np.array_equal(routes.agree(peers, offers), aligned.patch(patch)[-1])
    for masked in (True, False):
        name = "patch_masked" if masked else "patch_full"
        assert routes.score(d, masked) == r[name]
    h, slot, offers, actual, withheld = routes.original(d)
    trained = routes.agree(actual, offers)
    trained[withheld] = -1
    root = np.searchsorted(d["name"], routes.ROOT)
    count, _, coords = routes.walk(trained, root, h, slot[root])
    unknown = count < 0
    assert int(unknown.sum()) == 184
    np.testing.assert_array_equal(coords[~unknown], patch["ab"][~unknown])
    proposed = routes.infer(coords, h, ~unknown)
    ix = np.flatnonzero(~unknown)
    assert np.array_equal(
        np.where((actual[ix] >= 0) & ~unknown[actual[ix]], actual[ix], -1), proposed[ix]
    )
    # The scorer sees no peer names when turning positions back into
    # contacts. Falsifying one offer changes the reconstructed graph.
    mutual = routes.agree(proposed, offers)
    i, j = np.argwhere((mutual >= 0) & withheld & ((h == 0)[:, None]))[0]
    assert mutual[i, j] == actual[i, j] >= 0
    offers[i, j] = False
    assert routes.agree(proposed, offers)[i, j] == -1
    g = nx.Graph(
        (i, int(j)) for i, row in enumerate(patch["adjacent"]) for j in row if j >= 0
    )
    measured = nx.single_source_shortest_path_length(g, int(root))
    late = {int(d["name"][i]): t for i, t in measured.items() if d["clock"][i] < t}
    assert len(late) == 6
    assert {v["origin"]: v["inside_only"] for v in r["boundary_routes"]} == late
    for v in r["boundary_routes"]:
        path = v["to_observer_0"]
        assert path[0] == v["origin"] and path[-1] == routes.ROOT
        assert len(path) == len(set(path)) == v["reported"] + 1
        assert len(v["outside"]) >= 2 and not np.isin(v["outside"], d["name"]).any()
    for name, row in saved("peers").items():
        if name == "manifest_sha256":
            assert row == r[name]
            continue
        for key in (
            "holders",
            "placed",
            "tested_partners",
            "tested_enrolled",
            "minimum_count_exact",
        ):
            assert r[name][key] == row[key]
        for key in ("first_count_exact", "count_and_slot_exact"):
            assert r[name][key] == row["recorded"][key]
    full = r["prefix_full"]
    assert full["count_and_slot_exact"] == full["holders"] == 13113716
    assert full["tested_enrolled"] - full["tree_links"] == 4206545
    assert r["prefix_masked"]["outside_or_unplaced"] == 75158
    assert saved("peers")["prefix_full"]["all_consent"]["earlier"] == 8690961


def test_original_shells_and_order():
    same(ring.run(), saved("ring"))
    r = saved("ring")
    _, p = aligned.read()
    n = p["names"]
    ids = np.searchsorted(n, ring.RING)
    g = nx.Graph(
        (i, int(j)) for i, row in enumerate(p["adjacent"]) for j in row if j >= 0
    )
    for i, s in enumerate(ids):
        dist = nx.single_source_shortest_path_length(g, int(s), cutoff=18)
        assert [dist[int(j)] for j in ids] == r["first"][i]
        assert (
            np.bincount(list(dist.values())).tolist() == r["productive_shell_sizes"][i]
        )
    # Reachability from the previous-record recursion on the induced ring.
    # Only the first five writes including home are used in the obstruction.
    commits = nx.DiGraph()
    for t in range(4):
        for i in range(6):
            for k in (-1, 0, 1):
                commits.add_edge((i, t), ((i + k) % 6, t + 1))
    for i in range(6):
        opposite = (i + 3) % 6
        for t in (0, 4):
            assert not nx.has_path(commits, (i, t), (opposite, 2))
            assert not nx.has_path(commits, (opposite, 2), (i, t))
        chain = [((i + t % 2) % 6, t) for t in range(5)]
        assert all(commits.has_edge(a, b) for a, b in pairwise(chain))


def test_moving_and_planar_controls():
    r = saved("ring")
    _, p = aligned.read()
    ix = np.searchsorted(p["names"], ring.RING)
    # Directly integrate both signed frames, without using the cosine
    # quotient in the receipt. Check every distinct event pair.
    a, b, _, _ = ends.calibration()
    ab = p["ab"][ix]
    coeff = np.c_[ab, p["versions"][ix] % 2 - ab.sum(axis=1)]
    for key, frame in [("moving", a), ("moving", b), ("planar", None)]:
        if frame is None:
            phi = np.pi * np.arange(6) / 3
            shape = np.c_[np.cos(phi), np.sin(phi)]
        else:
            shape = coeff @ frame
            shape -= shape.mean(axis=0)
            shape /= np.linalg.norm(shape[0])
        scales = r[key]["radii"]
        times = r[key]["times"]
        samples = [(j, i) for j in range(len(scales)) for i in range(6)]
        ok = 0
        for (u, i), (v, j) in combinations(samples, 2):
            dr = np.linalg.norm(scales[u] * shape[i] - scales[v] * shape[j])
            dt = times[v] - times[u]
            assert abs(dt - dr) > 1e-4
            assert (dt > dr) == (v - u >= r["first"][i][j])
            ok += int(dt > dr)
        assert ok == r[key]["causal"]


def test_exact_failure_at_nineteen():
    bound = saved("ring")["limits"]
    ratios = [F(i, bound["denominator"]) for i in bound["strict_ratio_bounds_from_1"]]
    assert len(ratios) == 16
    q = ring.QHI
    assert 1 - 2 / (3 + 2 / sqrt(5)) < float(q) < 1
    # Check every implication by squaring twice, independently of
    # the bound search. The two radicals must sum to at least x+y.
    y = 1 / ratios[0]
    assert 1 + y * y - 2 * q * y >= (y + q) ** 2
    for x, z in pairwise(ratios):
        y = 1 / z
        a = 1 + x * x - 2 * q * x
        b = 1 + y * y - 2 * q * y
        c = (x + y) ** 2 - a - b
        assert a > 0 and b > 0 and (c <= 0 or 4 * a * b >= c * c)
    t = ratios[-1]
    assert 1 + t * t - 2 * q * t >= (t + q) ** 2
    # Force a failing control by freezing the scale and spacing.
    # On three opposite pairs a two-write separation then gives a
    # false causal relation.
    assert 2 * sqrt(2 - 2 * float(q)) > 2
