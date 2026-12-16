"""Independent source of every opening load, excluding seven journal fields."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from .assess import HASH
from .stream import DEFAULT, HERE, PIN, ROOT, ROW, SLICE, digest, read_verified


def compare(p, root, visits):
    assert digest(p) == HASH
    manifest = read_verified("manifest.json", PIN, ROOT)
    layout = json.loads((root / "layout.json").read_text())
    assert layout["manifest"] == PIN and layout["source"] == HASH
    assert digest(root / "index.i32") == layout["index"]
    n = manifest["owners"]
    index = np.memmap(root / "index.i32", dtype="<i4", mode="r", shape=(n,))
    data = np.memmap(p, dtype=ROW, mode="r")
    load = np.array([0, 1, 1, 1, 1, 1, 2], np.uint8)
    table = np.zeros((3, 3), np.int64)
    start = matched = 0
    h = sha256()
    inputs = sha256()
    with visits.open("rb") as src:
        while stream := src.read(12 * (1 << 20)):
            h.update(stream)
            v = np.frombuffer(stream, np.uint8).reshape(-1, 12)
            ids = index[start : start + len(v)]
            keep = ids >= 0
            assert np.array_equal(
                ids[keep], np.arange(matched, matched + int(keep.sum()))
            )
            home = load[v[keep, 0]]
            inputs.update(home)
            other = (data["reports"][matched : matched + len(home)] & 3).astype(
                np.uint8
            )
            table += np.bincount(3 * home + other, minlength=9).reshape(3, 3)
            start += len(v)
            matched += len(home)
    assert start == n and matched == len(data) and table.trace() == matched
    assert h.hexdigest() == manifest["files"][SLICE + "/material/visits.u8"]["sha256"]
    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "index_sha256": layout["index"],
        "visits_sha256": h.hexdigest(),
        "opening_sequence": inputs.hexdigest(),
        "table": table.tolist(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "--visits", type=Path, default=DEFAULT.parent / "material" / "visits.u8"
    )
    parser.add_argument("--out", type=Path, default=HERE / "stock.json")
    a = parser.parse_args()
    out = compare(a.scratch, a.folder, a.visits)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    print(out)
