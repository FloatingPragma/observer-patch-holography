"""Recover visit priority on the homes of the Level 202 repair groups."""

import argparse
from collections import Counter
from pathlib import Path
import zlib
from hashlib import sha256
import json

import numpy as np

from ...dynamics import _layers
from . import collective_index as ci, neutral_control as nc
from ..rest_reference.eligible import require


def source(root, archive):
    """Authenticate the whole two arrays while retaining only the indexed homes."""
    manifest = ci.g.clock.checked(
        ci.g.BASE / "receipts" / ci.g.NAME / "manifest.json", ci.g.PIN
    )
    files = json.loads(manifest)["files"]
    meta, pat = [json.loads(nc.pinned(root, k, v)) for k, v in nc.PINS.items()]
    require(
        meta["manifest_sha256"] == pat["manifest_sha256"] == ci.g.PIN
        and pat["labels"] == nc.LABELS,
        "input registration",
    )
    indices = np.concatenate(
        [
            np.frombuffer(raw, "<u4", offset=16 + 24 * f["count"])
            for f, raw in ci.pages(root, meta["index"]["groups"], b"LDCG")
        ]
    )
    require(len(indices) == ci.HOMES and indices.max() < ci.g.N, "member rows")
    rows, inv = np.unique(indices, return_inverse=True)
    require(len(rows) == ci.HOMES, "distinct rows")

    def gather(name, dtype, width, slots):
        entry = files[ci.g.NAME + "/material/" + name]
        digest = sha256()
        blocks = []
        start = 0
        with (archive / "material" / name).open("rb") as inp:
            while buf := inp.read(524288 * width * np.dtype(dtype).itemsize):
                digest.update(buf)
                x = np.frombuffer(buf, dtype).reshape(-1, width)
                lo, hi = np.searchsorted(rows, [start, start + len(x)])
                blocks.append(x[rows[lo:hi].astype(np.int64) - start, slots].copy())
                start += len(x)
            require(
                start == ci.g.N
                and inp.tell() == entry["bytes"]
                and digest.hexdigest() == entry["sha256"],
                name,
            )
        return np.vstack(blocks)[inv.ravel()]

    peers = gather("neighbors.u32", "<u4", 3, slice(None))
    ranks = gather("rows.u8", "<u2", 24, slice(4, 7))
    return indices, peers, ranks, meta, pat


DATA = Path(__file__).with_suffix(".bin")
PIN = "e296a8f0fc5dd6e1a40520b2167f46900f63e5b1beaf69a53dc6d57951e2ff6a"


def groups():
    return ci.unpack(ci.g.clock.checked(ci.DATA, ci.PIN))


def encode(indices, peers, ranks, meta, pat):
    """Retain relative order at shared ends only. The canonical group rows supply the key."""
    g, _, starts = groups()
    slots = np.full(len(g), -1, dtype="<i4")
    layouts = {}
    keys = {}
    for t in meta["topologies"]:
        if t["cycles"]:
            continue
        top = t["id"]
        sel = np.flatnonzero((g["topology"] == top) & ((g["flags"] & 3) == 0))
        if not sel.size:
            continue
        homes = starts[sel, None] + np.arange(t["homes"])
        edges = t["strict"] + t["quiet"]
        layouts[str(top)] = edges
        a, b = np.asarray(edges).T

        def priorities(x, y):
            u = homes[:, x]
            mask = peers[u] == indices[homes[:, y], None]
            require(mask.sum(axis=-1) == 1, "registered contact")
            return ranks[u][mask].reshape(u.shape)

        p = priorities(a, b)
        require(p == priorities(b, a), "reciprocal priority")
        for i, (x, y) in enumerate(edges):
            for j in range(i):
                if x in edges[j] or y in edges[j]:
                    require(p[:, i] != p[:, j], "tied incident priorities")
        patterns = pat["topologies"][str(top)]
        label = g["pattern"][sel].astype(int)
        bits = np.array([[int(b) for b in row[2]] for row in patterns])[label - 1]
        for j, (h, e) in enumerate(t["ends"]):
            strict = next(i for i, link in enumerate(t["strict"]) if h in link)
            require(
                (p[:, strict] < p[:, edges.index(e)]) == bits[:, j],
                "strict/quiet order",
            )
        for idx, k, order in zip(
            sel, label, p.argsort(axis=1, kind="stable").tolist(), strict=True
        ):
            layers = _layers([edges[i] for i in order])
            canonical = tuple(
                i for layer in layers for i in sorted(order[j] for j in layer)
            )
            key = (top, int(k), patterns[k - 1][1], canonical)
            slots[idx] = keys.setdefault(key, len(keys))
    require(len(keys) < 65535 and (slots >= 0).sum() == 134809, "closed trees")
    # Zero for excluded groups. Index other rows from one.
    raw = (
        json.dumps([layouts, list(keys)], separators=(",", ":")).encode()
        + b"\n"
        + (slots + 1).astype("<u2").tobytes()
    )
    return zlib.compress(raw, 9)


def unpack():
    g, _, _ = groups()
    meta, ids = zlib.decompress(ci.g.clock.checked(DATA, PIN)).split(b"\n", 1)
    shape, keys = json.loads(meta)
    slots = np.frombuffer(ids, "<u2").astype(int) - 1
    require(
        len(slots) == len(g)
        and (slots >= 0).sum() == 134809
        and slots.max() == len(keys) - 1,
        "index",
    )
    keep = slots >= 0
    ref = np.asarray([row[:2] for row in keys])[slots[keep]]
    require((g["flags"][keep] & 3) == 0, "open group")
    require(
        (ref[:, 0] == g["topology"][keep]) & (ref[:, 1] == g["pattern"][keep]),
        "pattern",
    )
    return g, slots, [(shape[str(t)], word, order) for t, _, word, order in keys]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path)
    parser.add_argument("--archive", type=Path, default=ci.g.MOUNT)
    args = parser.parse_args()
    if args.catalogue:
        require(
            zlib.decompress(encode(*source(args.catalogue, args.archive)))
            == zlib.decompress(DATA.read_bytes()),
            "visit table",
        )
    g, slots, keys = unpack()
    print(len(keys), Counter(g["repairs"][slots >= 0].tolist()))
