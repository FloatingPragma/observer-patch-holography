"""Re-index the common first receipts against the separate visit records, with hashes."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from .assess import HASH
from .stream import DEFAULT, PIN, ROOT, ROW, SLICE, digest, read_verified

PATHS = ["keys.u64", "neighbors.u32", "electric.i8"]


def receipt():
    run = read_verified("manifest.json", PIN, ROOT)
    expected = {k: run["files"][SLICE + "/material/" + k]["sha256"] for k in PATHS}
    return run["owners"], expected


def stage(p, folder, out):
    assert digest(p) == HASH
    n, expected = receipt()
    data = np.memmap(p, mode="r", dtype=ROW)
    keys = data["k"].copy()
    prev = -1
    off = 0
    out.mkdir(parents=True, exist_ok=True)
    index = out / "index.i32"
    h = sha256()
    with (folder / "keys.u64").open("rb") as source, index.open("xb") as dest:
        cursor = 0
        while chunk := source.read(1 << 24):
            h.update(chunk)
            block = np.frombuffer(chunk, "<u8")
            assert (block[1:] > block[:-1]).all() and int(block[0]) > prev
            prev = int(block[-1])
            assert prev < 2**32
            end = keys.searchsorted(prev, side="right")
            chosen = keys[off:end]
            ids = block.searchsorted(chosen)
            assert np.array_equal(block[ids], chosen)
            arr = np.full(len(block), -1, dtype="<i4")
            arr[ids] = np.arange(off, end, dtype="<i4")
            dest.write(arr.tobytes())
            cursor += len(block)
            off = end
    assert off == len(data) and cursor == n and h.hexdigest() == expected["keys.u64"]
    print("joined", off, "on", n, flush=True)
    for name in PATHS[1:]:
        h = sha256()
        with (folder / name).open("rb") as source, (out / name).open("xb") as dest:
            while chunk := source.read(1 << 24):
                h.update(chunk)
                dest.write(chunk)
        assert h.hexdigest() == expected[name]
        print(name, h.hexdigest(), flush=True)
    report = {"manifest": PIN, "source": HASH, "index": digest(index), "raw": expected}
    (out / "layout.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--input", type=Path, default=DEFAULT.parent / "material")
    a = parser.parse_args()
    stage(a.scratch, a.input, a.directory)
