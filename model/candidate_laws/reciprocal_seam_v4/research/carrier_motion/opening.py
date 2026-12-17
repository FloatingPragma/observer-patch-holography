"""A charged write on a five-holder path in the certified Level 202 prefix."""

import argparse
import hashlib
import json

import numpy as np

from . import aligned, slice
from .registration import HERE, digest

GUIDE = [1597171498, 1597171509, 1597171517, 1597171519, 1597171516]
FILE = HERE / "opening.json"


def read():
    rec = json.loads(FILE.read_bytes())
    source, data = aligned.read()
    assert rec["manifest_sha256"] == source["manifest_sha256"] == slice.MANIFEST
    assert all(v == source["files_sha256"][k] for k, v in rec["files_sha256"].items())
    assert rec["guide"] == GUIDE
    ids = np.searchsorted(data["names"], GUIDE)
    assert np.array_equal(data["names"][ids], GUIDE)
    assert np.array_equal(data["versions"][ids], rec["first_at_0"])
    rows = np.array(rec["rows"], dtype=np.uint8)
    assert (rows[:, 47] == 1).all()
    assert rows[:, 0].tolist() == [1, 2, 0, 1, 1] and (rows[:, 1] == 1).all()
    assert set(np.flatnonzero((rows[:, 4:7] >> 4 == 1).any(axis=1))) == {1, 2}
    assert (abs(data["ab"][ids]).sum(axis=1) < 2 * slice.RADIUS).all()
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    # For all but the first holder these contacts exhaust even the
    # unilateral offers. Every cut to the right of an edge is sealed.
    for i, idx in enumerate(ids[1:], start=1):
        targets = {
            int(q)
            for j, q in enumerate(data["adjacent"][idx])
            if int(rows[i, 7]) >> j & 1
        }
        assert targets == set(ids[i - 1 : i]) | set(ids[i + 1 : i + 2])
    for i, (p, q, j, k, rank) in enumerate(rec["contacts"]):
        assert data["adjacent"][ids[i], j] == ids[i + 1]
        assert data["adjacent"][ids[i + 1], k] == ids[i]
        assert [int(data["ports"][ids[i], j]), int(data["ports"][ids[i + 1], k])] == [
            p,
            q,
        ]
        assert (int(rows[i, 7]) >> j) & (int(rows[i + 1, 7]) >> k) & 1
        assert ranks[i, j] == ranks[i + 1, k] == rank > 0
        if i == 1:
            assert rows[1, 4 + j] == 18 and rows[2, 4 + k] == 24
    assert [r[4] for r in rec["contacts"]] == [22, 1, 2, 25]
    return rec


def material():
    """Check the mounted manifest and return the five authenticated tables."""
    source, data = aligned.read()
    folder = slice.BASE / slice.RUN
    assert digest(folder / "manifest.json") == slice.MANIFEST
    meta = json.loads((folder / "manifest.json").read_bytes())
    assert meta["release"] == source["release"] and meta["seed"] == source["seed"]
    hashes = {}

    def table(name, dtype, cols=None):
        key = "material/" + name
        path = folder / key
        with path.open("rb") as f:
            h = hashlib.file_digest(f, "sha256").hexdigest()
        assert (
            h
            == source["files_sha256"][key]
            == meta["files"][slice.RUN + "/" + key]["sha256"]
        )
        hashes[key] = h
        n = meta["owners"]
        return np.memmap(path, dtype=dtype, mode="r", shape=(n, cols) if cols else (n,))

    return (
        source,
        data,
        hashes,
        table("keys.u64", "<u8"),
        table("rows.u8", "u1", 48),
        table("neighbors.u32", "<u4", 3),
        table("reverse.u8", "u1", 3),
        table("ports.u8", "u1", 3),
    )


def extract():
    source, data, hashes, keys, primary, adjacent, reverse, mouths = material()
    ids = np.searchsorted(data["names"], GUIDE)
    ix = np.searchsorted(keys, GUIDE)
    assert np.array_equal(keys[ix], GUIDE)
    rows = primary[ix]
    peers = adjacent[ix]
    back = reverse[ix]
    ports = mouths[ix]
    assert np.array_equal(ports, data["ports"][ids])
    priorities = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    contacts = []
    for i in range(4):
        j = int(np.flatnonzero(peers[i] == ix[i + 1]).item())
        k = int(back[i, j])
        assert peers[i + 1, k] == ix[i] and back[i + 1, k] == j
        contacts.append(
            [int(ports[i, j]), int(ports[i + 1, k]), j, k, int(priorities[i, j])]
        )
    return {
        "release": source["release"],
        "run": source["run"],
        "seed": source["seed"],
        "manifest_sha256": slice.MANIFEST,
        "files_sha256": hashes,
        "guide": GUIDE,
        "first_at_0": data["versions"][ids].tolist(),
        "contacts": contacts,
        "rows": rows.tolist(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    check = extract()
    if args.verify:
        assert check == read()
    else:
        print(json.dumps(check, indent=2))
