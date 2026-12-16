"""Measure all local panels in the complete v5 Level 1-4 home journals."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.cloud.archive import read_verified

from .stream import DEFAULT, HERE, RECEIPTS, digest

INDEX = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"


def read(root, j):
    index = read_verified("campaign.json", INDEX, RECEIPTS)
    label = f"level{j}"
    link = index["runs"][label]
    run = read_verified("manifest.json", link["sha256"], RECEIPTS / label)
    path = next(root.joinpath(label).glob("*-seed*.npz"))
    assert digest(path) == run["files"][label + "/" + path.name]["sha256"]
    with np.load(path) as inp:
        assert int(inp["level"]) == j
        book = inp["first_receipts"]
    n = 20 * 4**j
    assert book.shape == (n, n) and book.dtype == np.uint16
    good = book != 65535
    t = (book >> 4).astype(np.int16)
    t[~good] = -1
    port = book & 3
    assert np.array_equal(t, t.T) and np.array_equal(t == 0, np.eye(n, dtype=bool))
    assert np.array_equal((port == 3) & good, t == 0)
    load = (book >> 2) & 3
    assert np.all((load == load.diagonal()) | ~good)
    return link["sha256"], t, port


def census(root, j):
    pin, t, port = read(root, j)
    hist = Counter()
    stats = Counter()
    example = {}
    for c, r0 in enumerate(t):
        a = np.flatnonzero(r0 == 1)
        keys = np.flatnonzero(r0 >= 0)
        stats["enrolled_pairs"] += len(keys)
        hist[len(a)] += 1
        if len(a) != 3:
            continue
        # Sort the unit arrivals by their recorded local slots. Hide all later ports.
        a = a[np.argsort(port[c, a])]
        assert np.array_equal(port[c, a], np.arange(3))
        assert np.array_equal(t[np.ix_(a, a)], 2 - 2 * np.eye(3, dtype=int))
        r = r0[keys].astype(np.int32)
        z = t[np.ix_(a, keys)].astype(np.int32)
        assert np.all(z >= 0)
        doubled = r + 1 - z
        assert np.all((doubled >= 0) & (doubled <= 2))
        active = doubled == 2
        k = active.sum(axis=0)
        assert np.array_equal(k > 0, r > 0)
        expected = np.where(k > 0, active.argmax(axis=0), 3)
        assert np.array_equal(expected, port[c, keys])
        surplus = 2 * r - doubled.sum(axis=0)
        ok = surplus >= 0
        # In common units 1/(2*max(1,k)), share excess among fully capped slots.
        d = np.maximum(k, 1)
        x = doubled * d + surplus * active
        two = 2 * d
        assert np.all(x[:, ok] >= 0) and np.array_equal(
            x.sum(axis=0)[ok], (two * r)[ok]
        )
        for i in range(3):
            assert np.all((abs(x[i] - two) + two * r - x[i] == two * z[i]) | ~ok)
        stats["trivalent_pairs"] += len(r)
        stats["tested_nonanchor_ports"] += len(r) - 4
        stats["port_swap_01_errors"] += int(np.count_nonzero(active[0] & active[1]))
        stats["contains_half"] += int(np.count_nonzero((doubled == 1).any(axis=0)))
        stats["chart_recovered"] += int(ok.sum())
        stats["defects"] += int((~ok).sum())
        stats["multiple_points"] += int(np.count_nonzero((k >= 2) & (surplus > 0)))
        witness = np.flatnonzero(k == 3)
        stats["minimal_three_centres"] += int(len(witness) > 0)
        stats["minimal_three_witnesses"] += len(witness)
        if len(witness) and "star" not in example:
            example["star"] = [
                c,
                *map(int, a),
                int(keys[witness[0]]),
                int(r[witness[0]]),
            ]
        if not ok.all() and "fail" not in example:
            i = int(np.flatnonzero(~ok)[0])
            example["fail"] = [
                c,
                *map(int, a),
                int(keys[i]),
                int(r[i]),
                *map(int, z[:, i]),
            ]
    return {
        "manifest_sha256": pin,
        "sites": len(t),
        "degree_counts": [hist[k] for k in range(4)],
        "counts": dict(stats),
        "first": example,
    }


def replay(root):
    return {"campaign_sha256": INDEX, "levels": [census(root, j) for j in range(1, 5)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT.parents[1])
    parser.add_argument("--out", type=Path, default=HERE / "spheres.json")
    a = parser.parse_args()
    out = replay(a.input)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    for item in out["levels"]:
        print(item["sites"], item["counts"], item["first"])
