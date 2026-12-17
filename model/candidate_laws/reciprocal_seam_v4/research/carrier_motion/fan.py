"""Original enrolments of five occupied Level 202 holders, with the cut witnesses."""

import argparse
import json

import numpy as np

from . import aligned, opening, slice
from .registration import HERE

# O (junction), A (attached to the exterior), B, C and D (beyond C).
HOLDERS = (1597158950, 1597158951, 1597158956, 1597160473, 1597160475)
EDGES = ((3, 0), (2, 0), (1, 0), (3, 4))
FILE = HERE / "fan.json"


def validate(rec):
    meta, data = aligned.read()
    for key in ("release", "run", "seed", "manifest_sha256"):
        assert rec[key] == meta[key]
    assert rec["manifest_sha256"] == slice.MANIFEST
    for key, h in rec["files_sha256"].items():
        assert meta["files_sha256"][key] == h
    assert rec["holders"] == list(HOLDERS)
    core = np.searchsorted(data["names"], HOLDERS)
    assert data["names"][core].tolist() == list(HOLDERS)
    assert rec["at_0"] == data["versions"][core].tolist() == [59, 58, 60, 60, 61]
    rows = np.array(rec["rows"], dtype=np.uint8)
    assert (rows[:, 47] == 1).all() and (rows[:, :2] == 1).all()
    rank = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    enrolled = set()
    for i, line in enumerate(rec["ports"]):
        assert len(line) == 3
        for j, (port, other, back, q, vote) in enumerate(line):
            assert port == data["ports"][core[i], j] and slice.PEER[port] == q
            mutual = (int(rows[i, 7]) >> j) & (vote >> back) & 1
            a = data["adjacent"][core[i], j]
            if mutual:
                assert a >= 0 and data["names"][a] == other
                assert data["adjacent"][a, back] == core[i]
                assert data["ports"][a, back] == q
                if other not in HOLDERS:
                    assert i == 1
                    continue
                t = HOLDERS.index(other)
                assert int(rank[i, j]) == int(rank[t, back]) > 0
                assert rec["ports"][t][back] == [
                    q,
                    HOLDERS[i],
                    j,
                    port,
                    int(rows[i, 7]),
                ]
                enrolled.add((i, t, port, q, int(rank[i, j])))
            else:
                assert a < 0
    directed = [
        (i, t, p, q, k) for i, t, p, q, k in enrolled if rec["at_0"][i] % 2 == 0
    ]
    directed.sort(key=lambda r: r[-1])
    assert [(i, t) for i, t, *_ in directed] == list(EDGES)
    assert [list(edge) for edge in directed] == rec["contacts"]
    assert len(enrolled) == 8
    return rec


def extract():
    meta, data, hashes, keys, rows, adjacent, reverse, ports = opening.material()
    ix = np.searchsorted(keys, HOLDERS)
    assert keys[ix].tolist() == list(HOLDERS)
    rank = np.ascontiguousarray(rows[ix, 8:14]).view("<u2")
    result = {k: meta[k] for k in ("release", "run", "seed", "manifest_sha256")}
    ids = np.searchsorted(data["names"], HOLDERS)
    result.update(
        files_sha256=hashes,
        holders=list(HOLDERS),
        at_0=data["versions"][ids].tolist(),
        rows=rows[ix].tolist(),
    )
    reports = []
    for owner in ix:
        line = []
        for k in range(3):
            peer = adjacent[owner, k]
            back = reverse[owner, k]
            assert adjacent[peer, back] == owner and reverse[peer, back] == k
            line.append(
                list(
                    map(
                        int,
                        [
                            ports[owner, k],
                            keys[peer],
                            back,
                            ports[peer, back],
                            rows[peer, 7],
                        ],
                    )
                )
            )
        reports.append(line)
    result["ports"] = reports
    links = []
    for i, j in EDGES:
        k = np.flatnonzero(adjacent[ix[i]] == ix[j]).item()
        p, _, _, q, _ = reports[i][k]
        links.append([i, j, p, q, int(rank[i, k])])
    result["contacts"] = links
    return validate(result)


def read():
    return validate(json.loads(FILE.read_bytes()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    fresh = extract()
    if args.verify:
        assert fresh == read()
    else:
        print(json.dumps(fresh, indent=2))
