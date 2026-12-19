"""Authenticate the complete Arc release before decoding its no-pulse reports."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import receive
from ..campaign import RUNS
from ..verify import RELEASE, digest

PULSE = "a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8"
QUIET = "b993374aed660ec108de2ee7f9c03019fa8fc00ec03f03fe010230543b11d621"


def index(folder, pin, release):
    data = (Path(folder) / "manifest.json").read_bytes()
    if sha256(data).hexdigest() != pin:
        raise ValueError("unexpected release digest")
    info = json.loads(data)
    if (info["release"] != release or info["law"] != "Unison Arc"
            or set(info["runs"]) != {f"L{level}-{seed}" for level, seed in RUNS}):
        raise ValueError("wrong campaign")
    return info["runs"]


def manifest(root, row):
    path = root / row["manifest"]
    if digest(path) != {k: row[k] for k in ("bytes", "sha256")}:
        raise ValueError("run manifest digest")
    return json.loads(path.read_bytes())


def delivered(root, level, seed):
    key = f"L{level}-{seed}"
    root = Path(root)
    quiet = root / "unforced"
    pulse = manifest(root, index(root, PULSE, RELEASE)[key])
    row = index(quiet, QUIET, "20261218-unforced-v1")[key]
    info = manifest(quiet, row)
    folder = quiet / key
    for name in ("home.json", "versions.npz", "pass.npz"):
        if digest(folder / name) != info["files"][name]:
            raise ValueError(f"{key} input digest for {name}")
    if info["files"]["home.json"] != pulse["files"]["home.json"]:
        raise ValueError("unmatched load journal")
    log, tape, hands, receipts = receive.both_with_hands(seed, folder=folder)
    if (log["level"] != level or len(log["faces"]) != row["homes"]
            or log["passes"] != row["passes"] or log["strict_repairs"] != row["strict"]
            or not info["settled"] or not info["complete_sphere"]
            or info["settlement"] != {k: log[k] for k in info["settlement"]}
            or receipts != info["receipts"]
            or receipts["first"]["active_sha256"] != row["active_sha256"]
            or {0, 2}.issubset(log["final_loads"])):
        raise ValueError("inconsistent settlement or delivery")
    flux = receive.loads(log, tape)
    if np.any(tape["rate"][:, :, 3]):
        raise ValueError("unexpected impulse")
    provenance = dict(run=key, manifest=row["sha256"], writes=log["passes"],
                      receivers=[r["receiver"] for r in receipts.values()],
                      active=receipts["first"]["active_sha256"])
    return log, tape, flux, hands, provenance


def reports(root, level, seed):
    log, tape, flux, hands, provenance = delivered(root, level, seed)
    return log["faces"], tape, flux, hands, provenance
