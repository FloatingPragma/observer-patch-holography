"""Use only one offer difference and a measured 3-vector in the sign reader."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import erf

from ..compass import archive, late
from ..ranging import packet
from ...unison_weave.continuity import endpoints
from . import collect, read

HERE = collect.HERE
VIEW = HERE / "pairs"


def pins():
    return dict(
        plan=archive.digest(HERE / "BLIND_PLAN.md"),
        contacts=archive.digest(packet.VIEW / "hashes.json"),
        **{
            k: v
            for k, v in collect.commitments().items()
            if k in ("dipoles", "manifest")
        },
    )


def export(root, dest):
    meta = pins()
    if archive.digest(root / "manifest.json") != meta["manifest"]:
        raise ValueError("changed full manifest")
    dest.mkdir(exist_ok=False)
    files = {}
    for key in collect.cases():
        (info, one), (other, two) = late.deliveries(key, root)
        peer = min(info["neighbors"][0])
        readings = []
        for head, tape, station, partner in (
            (info, one, 0, peer),
            (other, two, peer, 0),
        ):
            address, _ = endpoints(head)
            side = address[station, head["partners"][station].index(partner)]
            pair = np.column_stack([tape[k][late.FIRST :, side] for k in ("lo", "hi")])
            readings.append(pair)
        np.testing.assert_array_equal(*readings, strict=True)
        path = dest / (key + ".npy")
        np.save(path, readings[0], allow_pickle=False)
        files[path.name] = archive.digest(path)
        print(key, peer, len(readings[0]), flush=True)
    (dest / "hashes.json").write_text(
        json.dumps(dict(**meta, files=files), indent=1) + "\n"
    )


def answer(y, offer, axis):
    """An answer for an arbitrary fixed unit axis. No load input."""
    v = np.asarray(y)
    a, b = offer
    n = np.asarray(axis)
    if (
        v.shape != (3,)
        or n.shape != (3,)
        or abs(n @ n - 1) > 1e-9
        or np.linalg.norm(v) == 0
    ):
        raise ValueError("invalid measured direction")
    threshold = erf((a - b) / np.sqrt(24))
    return 1 if n @ v / np.linalg.norm(v) > threshold else -1


def openings(view=VIEW):
    meta = json.loads((view / "hashes.json").read_bytes())
    files = meta.pop("files")
    if meta != pins() or list(files) != [k + ".npy" for k in collect.cases()]:
        raise ValueError("different experiment")
    for key in collect.cases():
        path = view / (key + ".npy")
        if archive.digest(path) != files[path.name]:
            raise ValueError("changed offers")
        pairs = np.load(path, allow_pickle=False)
        info, _ = archive.inputs(key)
        peer = min(info["neighbors"][0])
        _, _, first, address = packet.read(key)
        np.testing.assert_array_equal(
            pairs[:, 0] > pairs[:, 1], first[late.FIRST :, address[0, peer]]
        )
        if not np.isfinite(pairs).all() or (pairs[:, 0] == pairs[:, 1]).any():
            raise ValueError("unresolved contrast")
        x, y, ref = collect.sample(key)
        yield key, x, y, pairs, ref, peer


def report():
    out = {}
    for key, x, y, pairs, ref, peer in openings():
        z = (pairs[:, 0] - pairs[:, 1]) / np.sqrt(12)
        r = read.assess(x, y, z, ref)
        out[key] = dict(
            peer=peer,
            eligible=r["eligible"],
            excluded=r["excluded"],
            min_margin=r["min_margin"],
            **r["threshold"],
        )
    return dict(
        input=archive.digest(VIEW / "hashes.json"), decision="log(600)", starts=out
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        export(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1))
