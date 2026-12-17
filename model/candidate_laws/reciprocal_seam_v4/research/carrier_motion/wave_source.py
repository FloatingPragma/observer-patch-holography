"""Causal support of the field following a stopped one-charge passage.

Start at the two sides of every enrolled edge of the X tree. At each
additional field write add the opposite faces of all the live sides.
The exterior makes no contribution through the specified horizon.
"""

import argparse
import json

from . import compass_source as tree
from .beacon_source import fork
from .registration import HERE, digest

FILE = HERE / "wave_source.json"


def build(read, depth):
    case = tree.read()
    arms = [r for r in case["arms"] if r[:2] != ["Y", "T"]]
    seeds = [(case["names"][k], p) for k, _, p, *_ in arms]

    def other(d):
        a, p = d
        b, live = read(a)[p]
        q = fork.OTHER[p]
        assert read(b)[q] == (a, live)
        return b, q

    rank = {}
    rows = []
    front = seeds + [other(d) for d in seeds]
    order = []
    for _ in range(depth):
        following = set()
        for d in front:
            if d in rank:
                continue
            region = fork.cells(read, d)
            assert not region.intersection(rank) and len(region) % 6 == 0
            rank.update(dict.fromkeys(region, len(rows)))
            rows.append(len(region) // 6)
            following.update(other(x) for x in region)
        front = sorted(following - rank.keys())
        order.append(len(rows))
    edges = []
    owners = set()
    for d, i in sorted(rank.items()):
        b = other(d)
        owners.update([d[0], b[0]])
        j = rank.get(b, -1)
        if not read(d[0])[d[1]][1]:
            assert j == i
        elif j != i and (j < 0 or d < b):
            edges.append([*d, *b, i, j])
    links = []
    for d, row in zip(seeds, arms, strict=True):
        assert other(d) == (case["names"][row[1]], row[3])
        links.append([row[0] + row[1], rank[d], rank[other(d)]])
    return {"areas": rows, "upto": order, "links": links, "field": edges}, sorted(
        owners
    )


def collect(depth):
    read = fork.mounted()
    rec, owners = build(read, depth)
    lookup = {}
    for a in owners:
        bank = read(a)
        keys = fork.PORTS[:3] if 3 in bank else fork.PORTS[3:]
        assert set(bank) == set(keys)
        lookup[str(a)] = [keys[0]] + [
            bank[k][0] * (1 if bank[k][1] else -1) for k in keys
        ]
    assert build(fork.cached(lookup), depth) == (rec, owners)
    return {
        "manifest_sha256": fork.MANIFEST,
        "compass_sha256": digest(tree.FILE),
        "depth": depth,
        "ports": lookup,
        "support": rec,
    }


def read():
    raw = json.loads(FILE.read_bytes())
    assert raw["manifest_sha256"] == fork.MANIFEST and raw["compass_sha256"] == digest(
        tree.FILE
    )
    assert build(fork.cached(raw["ports"]), raw["depth"])[0] == raw["support"]
    return raw


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--depth", type=int, default=4)
    opt = cli.parse_args()
    if opt.verify:
        data = read()
        assert collect(data["depth"]) == data
    else:
        print(json.dumps(collect(opt.depth), separators=(",", ":")))
