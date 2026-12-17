"""Optional audit of the 352-pair selection from a pinned two-ring archive extract.

Inputs stop before free release. The public field tables identify the centres.
The extra archive rows record which of their exits remain available.
"""

import argparse
import gzip
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import field_sites, pair_sites

RINGS = "13c44a5dccbf2c07350215c11fa61e1799c8df77866fa588d549ac1ccc5fa595"
TABLES = {
    "negative": "081565d1e8f02ef234cfa2f098d49cad3ff28fcb01cdccf0200b254996253500",
    "neutral": "d8be2c7337419ceee088baf1f078953292b8978be11e01a0976ab69070bdcd66",
    "positive": "17c0012fc7aa8e46f084c601fa8720a282e75f196f35f31eb218a67922fb8d3d",
}


def centres(folder, sites, charge):
    tables = []
    for name, digest in TABLES.items():
        path = folder / f"{name}.csv.gz"
        assert sha256(path.read_bytes()).hexdigest() == digest
        with gzip.open(path, "rt") as f:
            tables.append(np.loadtxt(f, dtype=np.int32, delimiter=",", skiprows=1))
    published = np.vstack(tables)
    views = list(field_sites._charts(sites))
    observed = np.column_stack(
        [sites["c"], views[0][:, 0], *(v[:, 1] for v in views), views[0][:, 2], charge]
    )
    assert observed.shape == (896813, 8)
    keys = field_sites._key(views[0])
    assert len(np.unique(keys)) == len(keys)
    order = field_sites._key(published[:, [1, 2, 6]]).argsort()
    assert np.array_equal(published[order], observed[keys.argsort()])


def screen(rings, fields):
    with rings.open("rb") as f:
        assert sha256(f.read()).hexdigest() == RINGS
    with np.load(rings) as d:
        start, sites, shared = d["center"], d["sites"], d["shared"] >= 0
        offers, links, peers = d["offers"], d["links"], d["nb"]
        lookup = np.full(len(shared), -1, dtype=np.int32)
        lookup[d["L1"]] = np.arange(len(peers))
    # Service priority is little-endian. Zero is an unenrolled gateway.
    priority = offers[:, 3:9:2].astype(np.int32) + 256 * offers[:, 4:9:2].astype(
        np.int32
    )
    load, charge = offers[:, 9], links[:, 6]
    assert np.all(shared[start] & (load[start] == 1) & (lookup[start] >= 0))
    assert np.all((offers[start, :3] & 3) == 1)
    assert np.all(links[start, :3] == 0) and np.all(priority[start] > 0)
    centres(fields, sites[start], charge[start])

    def exits(x, y):
        adj = peers[lookup[x]]
        active = (adj != y[:, None]) & (priority[x] > 0)
        available = np.any(active & shared[adj] & (load[adj] < 2), axis=1)
        unseen = np.any(active & ~shared[adj], axis=1)
        return available, unseen

    assert np.all(load[shared] <= 2)
    counts, directed = Counter(), set()
    for slot in range(3):
        peer = peers[lookup[start], slot]
        use = shared[peer] & (load[peer] == 1) & (charge[peer] != charge[start])
        x, y = start[use], peer[use]
        assert np.all(lookup[y] >= 0) and np.all(priority[y] < 65535)
        back = peers[lookup[y]] == x[:, None]
        assert np.all(back.sum(axis=1) == 1)
        assert np.array_equal(priority[y][back], priority[x, slot])
        assert np.all(links[y, :3][back] == 0)
        a, b = exits(x, y)
        c, d = exits(y, x)
        extra, unknown = a | c, b | d
        keep = ~(extra | unknown)
        counts["open"] += int(extra.sum())
        counts["missing"] += int((unknown & ~extra).sum())
        counts["admitted"] += int(keep.sum())
        for i, j in zip(x[keep], y[keep], strict=True):
            directed.add((int(sites["k"][i]), int(sites["k"][j])))
    # Consult the selected registrations only after screening every input.
    records = pair_sites.cases()
    assert counts == {"open": 1302001, "missing": 1, "admitted": 365}
    assert len(directed) == counts["admitted"]
    pairs = Counter(tuple(sorted(edge)) for edge in directed)
    assert Counter(pairs.values()) == {1: 339, 2: 13}
    assert pairs == {tuple(sorted(r["homes"])): r["centres"] for r in records}
    assert all(tuple(r["homes"]) in directed for r in records)
    assert all(r["homes"] == sorted(r["homes"]) for r in records if r["centres"] == 2)
    return dict(starts=sum(counts.values()), **counts, distinct=len(pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rings", type=Path)
    parser.add_argument("fields", type=Path)
    args = parser.parse_args()
    print(screen(args.rings, args.fields))
