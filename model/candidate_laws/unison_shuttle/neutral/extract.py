"""Read both full seals. Cache only the prefix needed for the neutral test."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from .. import records
from ..relays import audit

HERE = Path(__file__).parent
PLAN = "4ab7ee46de9fe40ddd395d729de8c455476b66fc047d3077285bc70e9e5dafe8"
PINS = (*audit.PINS, ("shuttle/L3-1240030/quiet", HERE.parent / "relays" / "held_l3"))
NAMES = tuple(k.split("-")[1].split("/")[0] for k, _ in PINS)
END = 64


def extract(info, tape, end=END):
    assert "seed" not in info and info["passes"] >= end
    geom = {k: info[k] for k in ("level", "faces", "neighbors", "partners", "ballots")}
    a, b = reader.layout(geom).pair.T
    times = np.arange(end)[:, None]
    lab = tape["lab"][:end]
    words = sphere._codes(info).reshape(-1, info["passes"], 3)
    left = (lab[:, a] == b[:, None]).argmax(2)
    right = (lab[:, b] == a[:, None]).argmax(2)
    x = words[a, times, left].astype(int)
    y = words[b, times, right].astype(int)
    gains = x // 3 % 3 - x // 27
    np.testing.assert_array_equal(gains, y // 27 - y // 3 % 3)
    odd = (x // 27 + y // 27) % 2 == 1
    gap = tape["lo"][:end] - tape["hi"][:end]
    side = x // 3 % 3 - y // 3 % 3
    np.testing.assert_array_equal(side, np.sign(gap) * odd)
    chosen = side * (left == 2) * (right == 2)
    return dict(
        geom=np.array(json.dumps(geom, sort_keys=True)),
        gains=gains.astype("i1"),
        chosen=chosen.astype("i1"),
        contrast=gap[0].copy(),
        rates=tape["rate"][:end].copy(),
    )


def fingerprint(data):
    h = sha256()
    h.update(str(data["geom"]).encode())
    for field, dt in (
        ("contrast", "<f8"),
        ("gains", "i1"),
        ("chosen", "i1"),
        ("rates", "<f8"),
    ):
        h.update(data[field].astype(dt).tobytes())
    return h.hexdigest()


def one(root, name, key, pin, target):
    manifest = (root / "manifest.json").read_bytes()
    assert manifest == (pin / "manifest.json").read_bytes()
    assert (root / "receipts.json").read_bytes() == (pin / "receipts.json").read_bytes()
    info, tape, _, receipts = records.receive(
        root, key, json.loads(manifest)["cases"][key]
    )
    assert receipts == json.loads((pin / "receipts.json").read_bytes())[key]
    assert [r["receiver"] for r in receipts] == [0, 1279]
    assert set(info["final_loads"]) == {1}
    data = extract(info, tape)
    meta = dict(
        manifest=sha256(manifest).hexdigest(),
        active=receipts[0]["active_sha256"],
        writes=info["passes"],
        prefix=fingerprint(data),
    )
    np.savez(target / (name + ".npz"), meta=json.dumps(meta), **data)
    print(name, meta, flush=True)


def run(runs, target):
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    target.mkdir(parents=True, exist_ok=True)
    for name, (key, pin) in zip(NAMES, PINS, strict=True):
        one(runs / ("shuttle-L3-" + name), name, key, pin, target)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
