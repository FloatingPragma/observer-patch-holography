"""Check a stock substitution by pattern. Follow up on one fresh six-holder tree."""

import gzip
import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np

from ...dynamics import Sector

PINS = {
    "collective.json": "e048af98dd2c6a7c78dd24956ee67547c4366ae9d2cef8554b99d2bfc7afcabc",
    "collective-patterns.json": "83da5be14bcc281d3703c7884c29510457f1253e1f915c16c8a2bff3ffc20454",
}
EDGES = ((0, 1), (2, 4), (3, 5), (0, 2), (4, 5))
NEUTRAL = (1, 4, 5)
EXAMPLE = 4085446856
LABELS = {"A": [2, -3], "B": [2, 0], "C": [0, -3], "D": [0, 0]}


def pinned(directory, name, digest):
    raw = (directory / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Wrong catalogue version for {name}")
    return raw


def index(directory, metadata):
    counts = Counter()
    example = None
    for page in metadata["index"]["groups"]:
        b = gzip.decompress(pinned(directory, page["path"], page["sha256"]))
        size = page["count"]
        assert struct.unpack_from("<4sIII", b) == (b"LDCG", 1, size, page["homes"])
        at = 16 + 24 * size
        for offset, slot, n, flags, t, k in struct.iter_unpack(
            "<4xIBBxBHH8x", b[16:at]
        ):
            counts[t, k, bool(flags & 3)] += 1
            if 3 * offset + slot == EXAMPLE:
                assert (t, k, n, flags & 3) == (2, 292, 3, 0) and example is None
                example = list(struct.unpack_from("<6I", b, at))
            at += 8 * n
        assert at == len(b)
    assert example is not None
    return counts, example


def classify(t, letters):
    # Every strict pair has one post-repair neutral, so both ends of
    # a quiet bridge are at most one strict swap from a neutral each.
    n = t["repairs"]
    assert 3 <= n <= 8 and len(letters) == 2 * n
    assert sorted(sum(t["strict"], [])) == list(range(2 * n))
    assert len(t["quiet"]) == t["bridges"] == n - 1 + t["cycles"]
    for a, b in t["strict"]:
        assert letters[a] + letters[b] in ("AD", "DA", "BC", "CB")
    u = {i for i, x in enumerate(letters) if x in "BD"}
    assert len(u) == n
    graph = nx.Graph(t["strict"] + t["quiet"])
    assert len(graph) == 2 * n and nx.is_connected(graph)
    assert max(dict(graph.degree()).values()) <= 3
    assert len(graph.edges) == 2 * n - 1 + t["cycles"]
    dist = Counter()
    for a in u:
        reach = nx.single_source_shortest_path_length(graph, a, cutoff=3)
        dist[min(reach[b] for b in u.intersection(reach) if a != b)] += 1
    direct = sum(a in u and b in u for a, b in t["quiet"])
    return {
        "groups": 1,
        "neutral_slots": n,
        "bridges": len(t["quiet"]),
        "direct_groups": int(direct > 0),
        "direct_bridges": direct,
        **{f"slots_distance_{k}": dist[k] for k in (1, 2, 3)},
    }


def census(directory):
    meta, pat = (json.loads(pinned(directory, k, v)) for k, v in PINS.items())
    assert pat["labels"] == LABELS
    assert meta["manifest_sha256"] == pat["manifest_sha256"]
    counts, rows = index(directory, meta)
    groups = {
        k: Counter()
        for k in ("all", "closed_tree", "open_tree", "one_ring", "two_rings")
    }
    for t in meta["topologies"]:
        entry = t["id"]
        patterns = pat["topologies"][str(entry)]
        assert len(patterns) == t["patterns"]
        if entry == 2:
            assert tuple(map(tuple, t["strict"] + t["quiet"])) == EDGES
            assert patterns[291] == [100, "CBCCBB", "1111"]
        for k, (freq, letters, bits) in enumerate(patterns, 1):
            assert len(bits) == 2 * t["bridges"]
            outcomes = classify(t, letters)
            for opened in (False, True):
                n = counts.pop((entry, k, opened), 0)
                freq -= n
                if n:
                    assert not (opened and t["cycles"])
                    key = (
                        "open_tree" if opened else "closed_tree",
                        "one_ring",
                        "two_rings",
                    )[t["cycles"]]
                    for bucket in (groups[key], groups["all"]):
                        bucket.update(
                            {field: n * val for field, val in outcomes.items()}
                        )
            assert freq == 0
    assert not counts
    return {
        "run": meta["run"],
        "manifest_sha256": meta["manifest_sha256"],
        "catalogue_sha256": PINS,
        "group": EXAMPLE,
        "archive_rows": rows,
        "patterns": sum(t["patterns"] for t in meta["topologies"]),
        "counts": groups,
    }


def guide(holes):
    stocks = {i: 0 if i in holes else 4 if i in NEUTRAL else 5 for i in range(6)}
    return Sector(EDGES, stocks, (-3, -3, -3, 0, 0))


def record(s, launch):
    x = s.evolve(3, launch)
    return {
        "odd_45_at_release": round(
            float(np.linalg.norm(launch - launch[s.swaps[4]]) ** 2 / 4), 12
        ),
        "lower_4_at_3": round(
            float(abs(x) ** 2 @ (np.asarray(s.words)[:, 4] == 5)), 12
        ),
        "field_24_at_3": round(float(abs(x) ** 2 @ np.asarray(s.fluxes)[:, 1]), 12),
    }


def trials():
    s = guide([4])
    symmetric = np.array(
        [float(all(w[i] == 5 for i in (0, 2, 3))) for w in s.words]
    ) / np.sqrt(3)
    trials = {"symmetric_one": record(s, symmetric)}
    for name, holes in (("intact", ()), ("all", NEUTRAL), ("sharp_4", (4,))):
        a = guide(holes)
        trials[name] = record(a, a.launch())
    return trials


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="LDC docs/LSS/data/reciprocal_seam_v4"
    )
    print(
        json.dumps(
            {**census(parser.parse_args().directory), "fresh": trials()}, indent=2
        )
    )
