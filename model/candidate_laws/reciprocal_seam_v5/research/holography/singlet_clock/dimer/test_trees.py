"""Check geometry, flux conservation, replay and the source-independent inequality."""

import json

import networkx as nx
import numpy as np

from .. import replay
from . import branches, ceiling, dates, guides, trees

HERE = replay.HERE / "dimer"


def test_references():
    for tree in trees.trees():
        short = tree.path.level == 202
        n = len(tree.homes)
        assert len(set(tree.homes)) == n == (26 if short else 185)
        assert len(tree.groups) == (5 if short else 8)
        graph = nx.Graph(tree.edges)
        assert nx.is_tree(graph) and max(dict(graph.degree()).values()) <= 3
        assert np.array_equal(tree.foot[:len(tree.path.homes)], np.arange(len(tree.path.homes)))
        x, y = guides.placements(n)
        distances = dict(nx.all_pairs_shortest_path_length(graph))
        near = [distances[i][j] <= 3 for i, j in zip(x, y, strict=True)]
        assert np.array_equal(near, branches.questions(tree)["close"])
        for src in ("alternating", "deposited", "zero"):
            a = tree.release(src)
            ext = -3*np.eye(n, dtype=int)
            for k, (i, j) in enumerate(tree.edges):
                ext[:, i] -= a.flux[:, k]
                ext[:, j] += a.flux[:, k]
            assert np.all(ext == ext[0])
            if src == "deposited":
                assert np.array_equal(a.flux[0], tree.reference)
                for group in tree.groups:
                    ceiling.check_entries(a, group, a.layer(group))
        assert np.array_equal(tree.line().release("alternating").flux,
                              guides.Release(len(tree.path.homes), 1).flux)


def test_branch_counts():
    saved = json.loads((HERE / "branches.json").read_bytes())
    assert json.loads(json.dumps(branches.simulate())) == saved
    err, n = dates.ERROR, dates.COPIES
    for run in saved["runs"]:
        plain, wait, sides = run["settings"]
        assert wait["period"] == sides["period"]
        for setting in (plain, wait, sides):
            assert all(abs(q["line"][i]-q["together"][i]) <= 2*err*n
                       for trials in setting["reports"].values() for q in trials
                       for i in (0, 1) if setting is not sides)
        for key in ("alternating", "removed"):
            for count in (plain["counts"][-1], sides["counts"][-1]):
                i = sides["counts"].index(count)
                assert min(wait["reports"][key][i]["together"])/n-err > .60
                assert max(sides["reports"][key][i]["together"])/n+err < .08
        for key in ("zero", "deposited"):
            r = plain["reports"][key][-1]
            assert min(r["vacancy"])/n-err > .93
            assert max(r["together"])/n+err < .007
        assert (wait["neutral"][-1]-sides["neutral"][-1])/n > .5+2*err


def test_all_inputs():
    actual = ceiling.report()
    assert actual == json.loads((HERE / "ceiling.json").read_bytes())
    bounds = np.array(actual["upper_millionths"])
    assert bounds.shape == (301, 3)
    assert np.all(bounds.max(axis=0) <= [1, 234, 62500])
    assert np.all(bounds[300] <= [1, 207, 29200])
    assert actual["short"]["deposited"] > .8
    assert actual["short"]["alternating"] < .09
