"""Independent use of the boundary replay and actual registered sector."""

import json
from itertools import product

import networkx as nx
import numpy as np

from ..boundary import reader
from ..consensus import native, response
from . import geometry, resolve


def test_cuts_and_geometry():
    out = json.loads((resolve.HERE / "proof.json").read_bytes())
    reg, F, k, D, Z = resolve.data()
    edges = [tuple(row[1:]) for row in reg["order"]]
    sites = reg["sites"]
    assert nx.is_tree(nx.Graph([e for i, e in enumerate(edges) if i not in (0, 6)]))
    assert out["geometry"] == geometry.check(sites, edges, resolve.BASE)
    assert out["cuts"] == resolve.cut_codes(sites, F @ D, k)
    assert out["cuts"]["archived"] == [6, -1, 7, 0]
    # Recompute each flux by crossing links rather than summing node balances.
    for n, nodes in enumerate(out["cuts"]["members"]):
        col = np.array([int(i in nodes) - int(j in nodes) for i, j in edges])
        assert not np.any(Z @ col)
        assert np.array_equal(
            F @ col, (F @ D)[:, [sites.index(i) for i in nodes]].sum(axis=1)
        )
        assert F[k] @ col == out["cuts"]["archived"][n]
    assert resolve.all_senders(reg, F, k) == out["native_trials"]
    assert not geometry.midpoint_clear((0, 0, 0), (2, 0, 0), (1, -1, 0), (1, 1, 0), 0)


def test_local_intervention():
    reg, F, k, D, Z = resolve.data()
    plan = response.tree(reg)
    out = json.loads((resolve.HERE / "proof.json").read_bytes())
    offsets = np.array(list(product(range(-4, 5), repeat=2))) @ Z
    candidates = F[:, None, :] + offsets[None, :, :]
    rows, cols = np.where((abs(candidates) <= 4).all(axis=2))
    words = candidates[rows, cols]
    assert len(words) == len(set(map(tuple, words))) == 13536
    probability = reader.returns(reader.panel(plan, 0), words, 4, 13)
    assert len(np.flatnonzero(rows == k)) == 20
    # Compare every member of the archive's equal-balance family to a native
    # release. The control has identical charges and no electric phase contrast.
    keys = plan["trees"][0]
    edges = [tuple(map(reg["sites"].index, reg["order"][j][1:])) for j in keys]
    neutral = []
    for n in np.flatnonzero(rows == k):
        word = words[n].tolist()
        p, count = native.native(reg, edges, keys, 1104, word, 4)
        assert count == 13 and abs(p - probability[n]) < 1e-11
        neutral.append(native.native(reg, edges, keys, 1104, word, 0)[0])
    assert np.ptp(neutral) < 1e-11 and np.ptp(probability[rows == k]) > 0.1
    H = np.array(
        [
            [int(s in members) for members in out["cuts"]["members"][::2]]
            for s in reg["sites"]
        ]
    )
    codes = words @ D @ H
    radius = resolve.read("consensus/counts")["radius"]
    assert len(set(map(tuple, codes))) > 1
    margin = min(
        np.diff(np.sort(probability[(codes == c).all(axis=1)])).min()
        for c in np.unique(codes, axis=0)
    )
    assert margin > 2 * radius + 1e-11
    observed = (
        out["native_trials"]["matched_counts"]["1104"] / out["native_trials"]["trials"]
    )
    near = words[abs(probability - observed) < radius]
    assert near.tolist() == [F[k].tolist()]
