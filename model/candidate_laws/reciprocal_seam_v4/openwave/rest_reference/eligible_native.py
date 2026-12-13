"""Recreate each selected triple's native priority and opening from its offsets."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

from . import eligible as el

SEED = 2026120202


def mix(x):
    x = np.asarray(x, dtype="<u8")
    x = (x ^ (x >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> 27)) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> 31)


def choice(k, stream, bound):
    k = k.astype("<u8")
    stream = np.broadcast_to(np.asarray(stream, dtype="<u8"), k.shape)
    v = mix(
        np.uint64(SEED)
        ^ mix(k + np.uint64(0x9E3779B97F4A7C15))
        ^ mix(stream + np.uint64(0xD1B54A32D192ED03))
    )
    # Reject rather than silently use the wrong stream in the exceptional case.
    el.require(v >= 2**64 % bound, "rejection sampling retry needed")
    return v % bound


def verify(a, h, b, keys, r, g, back, e):
    ka, kh, kb = keys[a], keys[h], keys[b]
    bh = mix(kh.astype("<u8") + SEED)
    bb = mix(kb.astype("<u8") + SEED)
    s, t = r[a, 3], r[a, 11]
    u, w = back[a, s], back[a, t]
    el.require(
        (bh != bb) & ((bh > bb) == (r[a, 4 + t] == 1)), "order from independent ballots"
    )
    for key, owner in ((ka, a), (kh, h), (kb, b)):
        draw = choice(key, 1, 7)
        el.require(
            np.where(draw == 0, 0, np.where(draw == 6, 2, 1)) == r[owner, 0], "home"
        )
    for key, slot in ((ka, s), (ka, t), (kh, u), (kb, w)):
        el.require(choice(key, 2 + slot, 16) > 0, "enrolment")
    el.require(
        (choice(ka, 52, 3) + 4 * choice(ka, 53, 3) == r[a, 13])
        & (choice(ka, 54, 2) == (r[a, 14] & 1))
        & (choice(ka, 56, 2) == (r[a, 15] & 1))
        & (choice(ka, 32, 157) == r[a, 12]),
        "terminal axes, self and trial",
    )
    tag = b"reciprocal-seam-electric\0" + struct.pack("<QQ", SEED, 0)
    bit = np.fromiter(
        (
            sha256(tag + struct.pack("<QQ", x, y)).digest()[0] & 1
            for x, y in zip(ka, kh, strict=True)
        ),
        dtype="i1",
        count=len(a),
    )
    el.require(
        (ka < kh) & (e[a, 6] == 3 * (bit - 1)) & (e[h, 6] == -3 * bit),
        "shot-zero opening",
    )
    return int((bh > bb).sum())


def check(work, index):
    raw = (el.HERE / "eligible.json").read_bytes()
    info = json.loads(raw)["issuer_index"]
    payload = index.read_bytes()
    el.require(sha256(payload).hexdigest() == info["sha256"], "issuer list")
    a = np.sort(np.frombuffer(payload, "<u4"))
    el.require((a[1:] > a[:-1]), "duplicate issuer")
    keys, core, r, g, back, e = el.inputs(work)
    first = 0
    all_ids = []
    for batch in np.array_split(a, 128):
        h, b = g[batch, r[batch, 3]], g[batch, r[batch, 11]]
        first += verify(batch, h, b, keys, r, g, back, e)
        all_ids.extend([batch, h, b])
    unique = len(np.unique(np.concatenate(all_ids)))
    return dict(
        manifest_sha256=el.PIN,
        seed=SEED,
        shot=0,
        eligible_sha256=sha256(raw).hexdigest(),
        issuer_index_sha256=info["sha256"],
        triples=len(a),
        distinct_owners=unique,
        birth_first=first,
        gate_first=len(a) - first,
        ties=0,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("index", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = check(args.work, args.index)
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(json.dumps(result, indent=2) + "\n")
    el.require(result == json.loads(out.read_bytes()), "changed results")
    print(result)
