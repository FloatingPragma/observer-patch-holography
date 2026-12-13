"""Join every eligible local comparison to its three original arrivals, if present."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np

from .eligible import BASE, HERE, PIN, inputs, require
from ..slice202.census import journal


def unpack(x):
    return [x // 16, (x // 4) % 4, x % 4] if x >= 0 else None


def classify(tags, horizon):
    heard = tags >= 0
    ticks = tags // 16
    for i in (1, 2):
        pair = heard[:, 0] & heard[:, i]
        require(np.abs(ticks[pair, 0] - ticks[pair, i]) <= 1, "arrival separation")
        for a, b in [(0, i), (i, 0)]:
            require(
                ticks[heard[:, a] & ~heard[:, b], a] == horizon,
                "missing reachable neighbour",
            )
    return dict(
        origins=int(heard.sum()),
        homes_per_triple=np.bincount(heard.sum(axis=1), minlength=4).tolist(),
        all_late=int((ticks > 7904).all(axis=1).sum()),
        all_early=int(((ticks <= 7904) & heard).all(axis=1).sum()),
    )


def read(work, archive):
    rec = BASE / "receipts/level202-r13952"
    manifest = (rec / "manifest.json").read_bytes()
    require(sha256(manifest).hexdigest() == PIN, "manifest")
    m = json.loads(manifest)

    def original(p):
        raw = p.read_bytes()
        spec = m["files"]["level202-r13952/" + p.name]
        require(sha256(raw).hexdigest() == spec["sha256"], p.name)
        return raw

    meta = json.loads(original(rec / "level202-central.json"))
    receiver = int(meta["observer_native_address"]) - int(meta["key_offset_base"])
    require(
        receiver == 1597151118 and meta["last_exact_version"] == 13952,
        "central receiver",
    )
    raw = original(archive)
    keys, core, r, g, _, _ = inputs(work)
    eligible = json.loads((HERE / "eligible.json").read_bytes())["issuer_index"]
    index = (work / "eligible.bin").read_bytes()
    require(sha256(index).hexdigest() == eligible["sha256"], "index")
    a = np.frombuffer(index, "<u4")
    homes = np.column_stack([a, g[a, r[a, 3]], g[a, r[a, 11]]])
    require(len(np.unique(homes)) == homes.size, "distinct homes")
    # Materialized uint64 keys avoid a widening copy in every journal block.
    tags = journal(BytesIO(raw), meta, keys.astype(np.uint64), core, r)[homes].astype(
        "<i4"
    )
    summary = classify(tags, meta["last_exact_version"])
    selected = json.loads((BASE / "long_13952.json").read_bytes())
    for ex in selected["examples"]:
        hit = np.flatnonzero(keys[a] == ex["owners"][0])
        require(
            len(hit) == 1 and keys[homes[hit[0]]].tolist() == ex["owners"], "selection"
        )
        require(
            [unpack(x) for x in tags[hit[0]].tolist()] == ex["arrival"], "held arrival"
        )
    payload = tags.tobytes()
    return dict(
        manifest_sha256=PIN,
        issuer_index_sha256=eligible["sha256"],
        journal_sha256=sha256(raw).hexdigest(),
        archive=archive.name,
        receiver=receiver,
        last_productive=meta["last_exact_version"],
        complete=False,
        covered=summary,
        examples=len(selected["examples"]),
        triples=len(a),
        binary_sha256=sha256(payload).hexdigest(),
    ), payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report, raw = read(args.work, args.archive)
    output = HERE / "arrivals.json"
    if args.write:
        output.write_text(json.dumps(report, indent=2) + "\n")
        (args.work / "arrivals.bin").write_bytes(raw)
    require(report == json.loads(output.read_bytes()), "arrival summary")
    print(report["covered"])
