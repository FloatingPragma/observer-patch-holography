"""Expose the two registered neighbours past G. Keep both endpoint reports."""

import argparse
import json

import numpy as np

from . import meeting_source as seven
from . import slice
from .registration import HERE, digest

FILE = HERE / "ruler_source.json"
NAMES = "ABCDEFGHI"


def aperture():
    record = seven.read()
    g = record["fork"][-1]
    extra = sorted(set(seven.inspect(record)[g]) - set(record["fork"]))
    assert len(extra) == 2
    return record["fork"] + extra


def check(data):
    original = seven.read()
    assert data["parent_sha256"] == digest(seven.FILE)
    for k in ("run", "release", "seed", "manifest_sha256", "files_sha256"):
        assert data[k] == original[k]
    assert data["names"] == aperture()
    assert [
        dict(zip(original["names"], original["facts"], strict=True))[s]
        for s in seven.FORK
    ] == data["facts"][:7]
    out = {}
    for i, (site, row) in enumerate(zip(data["names"], data["facts"], strict=True)):
        for j, (p, peer, back, q, other, left, right) in enumerate(row[4]):
            assert slice.PEER[p] == q
            if peer not in data["names"]:
                continue
            n = data["names"].index(peer)
            pair = data["facts"][n]
            assert pair[4][back] == [q, site, j, p, row[3], right, left]
            if (row[3] >> j) & (other >> back) & 1:
                assert left == right > 0
                edge = "".join(sorted([NAMES[i], NAMES[n]]))
                assert out.setdefault(left, edge) == edge
    assert sorted(out.items()) == [
        (4, "BC"),
        (5, "CD"),
        (6, "DE"),
        (9, "GI"),
        (10, "DG"),
        (11, "GH"),
        (15, "BF"),
        (26, "AB"),
    ]
    return [out[t] for t in sorted(out)]


def read():
    data = json.loads(FILE.read_bytes())
    check(data)
    return data


def extract():
    names = aperture()
    src, keys, nodes, _, versions, _, adj, back, ports, votes, rows = slice.read_inputs(
        slice.BASE
    )
    facts = []
    for site in names:
        x = int(np.searchsorted(keys, site))
        idx = int(np.searchsorted(nodes, x))
        assert keys[x] == site and nodes[idx] == x and rows[x, 47] == 1
        record = []
        for j in range(3):
            y = int(adj[x, j])
            k = int(back[x, j])
            assert adj[y, k] == x and back[y, k] == j
            record.append(
                list(
                    map(
                        int,
                        (
                            ports[x, j],
                            keys[y],
                            k,
                            ports[y, k],
                            votes[y],
                            int(rows[x, 8 + 2 * j]) + 256 * int(rows[x, 9 + 2 * j]),
                            int(rows[y, 8 + 2 * k]) + 256 * int(rows[y, 9 + 2 * k]),
                        ),
                    )
                )
            )
        facts.append(
            [
                int(versions[idx]),
                int(rows[x, 0]),
                int(rows[x, 1]),
                int(votes[x]),
                record,
            ]
        )
    data = {
        k: src[k] for k in ("run", "release", "seed", "manifest_sha256", "files_sha256")
    }
    data.update(parent_sha256=digest(seven.FILE), names=names, facts=facts)
    check(data)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    if cli.parse_args().verify:
        assert extract() == read()
    else:
        print(json.dumps(extract(), indent=1))
