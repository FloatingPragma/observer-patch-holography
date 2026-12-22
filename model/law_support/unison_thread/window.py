"""Export a verified home 0 delivery for checking the frozen short-window score."""

import argparse
import base64
import hashlib
import json
from pathlib import Path
import zlib
import numpy as np

from . import run, reader
from .confirm import KEY

VIEW = run.HERE / "confirm_view"


def export(root, target):
    info, tape, hands, seals = run.receive(KEY, 0, root)
    if "seed" in info or seals[0]["receiver"] != 0:
        raise ValueError("wrong delivery")
    target.mkdir(parents=True, exist_ok=False)
    (target / "manifest.json").write_bytes((root / "manifest.json").read_bytes())
    (target / "delivery.json").write_text(
        json.dumps(info, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(
        target / "measurements.npz",
        hand=hands,
        **{k: tape[k][:22] for k in ("lab", "lo", "hi")},
    )
    data = {
        k: run.booking.digest(target / k)
        for k in ("manifest.json", "delivery.json", "measurements.npz")
    }
    (target / "hashes.json").write_text(json.dumps(data, indent=1) + "\n")


def read():
    hashes = json.loads((VIEW / "hashes.json").read_bytes())
    files = ("manifest.json", "delivery.json", "measurements.npz")
    if hashes != {k: run.booking.digest(VIEW / k) for k in files}:
        raise ValueError("changed window")
    info = json.loads((VIEW / "delivery.json").read_bytes())
    with np.load(VIEW / "measurements.npz") as data:
        tape = dict(data)
    hands = tape.pop("hand")
    return info, tape, hands


def through(info, tape, t):
    """A decoder view of delivered comparisons. No independent seal is claimed."""
    if not 1 <= t <= min(info["passes"], len(tape["lo"])):
        raise ValueError("outside delivery")
    static = {
        k: info[k]
        for k in ("faces", "neighbors", "level", "partners", "initial_loads", "ballots")
    }
    prefix = reader.sphere._codes(info)[:, : 3 * t]
    raw = prefix.tobytes()
    final = prefix[:, -1] // 3 % 3
    strict = static["initial_loads"].count(0) - int((final == 0).sum())
    header = dict(
        static,
        passes=t,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=hashlib.sha256(raw).hexdigest(),
        final_loads=final.tolist(),
        strict_repairs=strict,
    )
    return header, {k: tape[k][:t].copy() for k in ("lo", "hi", "lab")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    export(args.root, args.target)
