"""Induced enrolled Level 202 contact patch for the paired-screen follow-ups."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import screen_inputs as src

FILE = Path(__file__).with_name("screen_patch.json.gz")
PIN = "def93614e715b4bc52d650cb08574656d5fd5328b3d96f9f54c91641f637cf2e"


def extract(folder):
    source = src.read()
    meta = (folder / "slice.json").read_bytes()
    assert sha256(meta).hexdigest() == source["patch_sha256"]
    commit = json.loads(meta)["source"]
    assert commit["manifest_sha256"] == source["manifest_sha256"]
    with np.load(folder / "slice.npz", allow_pickle=False) as data:
        assert {k: sha256(v.tobytes()).hexdigest() for k, v in data.items()} == commit[
            "patch"
        ]["array_sha256"]
        names = data["names"].astype(int)
        parity = data["versions"] % 2
        order = np.array([[3, 1, 10], [0, 2, 8]])[parity]
        matches = order[:, :, None] == data["ports"][:, None, :]
        assert np.all(matches.sum(axis=2) == 1)
        links = np.take_along_axis(data["adjacent"], matches.argmax(axis=2), axis=1)
        return np.column_stack([names, links, parity]).tolist()


def read():
    raw = gzip.decompress(FILE.read_bytes())
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("Patch digest")
    rows = np.array(json.loads(raw), dtype=np.int64)
    names, links, h = rows[:, 0], rows[:, 1:4].astype(np.int32), rows[:, 4]
    i, k = np.where(links >= 0)
    j = links[i, k]
    if not (
        np.all(np.diff(names) > 0)
        and np.all(h[i] + h[j] == 1)
        and np.array_equal(links[j, k], i)
    ):
        raise ValueError("Contact reciprocity")
    return names, links, h


if __name__ == "__main__":
    raw = json.dumps(extract(Path(sys.argv[1])), separators=(",", ":")).encode()
    digest = sha256(raw).hexdigest()
    print(digest)
    if digest != PIN:
        raise ValueError("Patch digest")
    FILE.write_bytes(gzip.compress(raw, mtime=0))
