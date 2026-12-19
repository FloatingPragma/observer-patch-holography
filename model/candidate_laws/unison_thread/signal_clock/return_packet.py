"""Same measured comparisons as the outbound test, applied to a reply and a blank."""

import json
from pathlib import Path
import sys
import numpy as np

from . import packet, reply
from .run import BASE, HERE, s

VIEW = HERE / "return_view"


def write(root, training, extra, dest):
    manifest = extra / "manifest.json"
    meta = json.loads(manifest.read_bytes())
    if (
        s.digest(root / "manifest.json") != reply.pin()["baseline"]
        or s.digest(training / "manifest.json")
        != s.digest(packet.VIEW / "manifest.json")
        or any(meta[k] != v for k, v in reply.plan().items())
        or set(meta["cases"]) != set(reply.ARMS)
    ):
        raise ValueError("wrong inputs")
    data, _ = packet.load()
    dest.mkdir(exist_ok=False, parents=True)
    (dest / "manifest.json").write_bytes(manifest.read_bytes())
    for name, reference, path in (("reply", "base", root), ("blank", "b109", training)):
        key = BASE + "-" + name
        if meta["cases"][key]["swaps"] != reply.ARMS[key][1]:
            raise ValueError("wrong exchange")
        base = BASE if name == "reply" else BASE + "-b109"
        before = packet.receive(path, base)
        after = packet.receive(extra, key)
        orig, delta = packet.row(before, after, "reply")
        for k, a in orig.items():
            np.testing.assert_array_equal(a, data[reference][k])
        if name == "blank":
            # Read the entire field, even if no transfers change.
            for col in ("lab", "rate", "close"):
                np.testing.assert_array_equal(before[1][col], after[1][col])
            for col in ("lo", "hi"):
                np.testing.assert_array_equal(before[1][col][174:], after[1][col][174:])
        np.savez_compressed(dest / (name + ".npz"), **delta)
    paths = sorted(dest.iterdir())
    (dest / "hashes.json").write_text(
        json.dumps({p.name: s.digest(p) for p in paths}, indent=1) + "\n"
    )


def load(view=VIEW):
    hashes = json.loads((view / "hashes.json").read_bytes())
    for name in ["manifest.json", "reply.npz", "blank.npz"]:
        if s.digest(view / name) != hashes[name]:
            raise ValueError("changed packet")
    meta = json.loads((view / "manifest.json").read_bytes())
    if any(meta[k] != v for k, v in reply.plan().items() if k != "numpy"):
        raise ValueError("changed plan")
    data = {}
    for name in ("reply", "blank"):
        with np.load(view / (name + ".npz")) as a:
            data[name] = dict(a)
    return data, meta["cases"]


if __name__ == "__main__":
    write(*map(Path, sys.argv[1:]))
