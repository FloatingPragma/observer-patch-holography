"""Only the six manifest-pinned Shuttle deliveries. No private seal signs."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import records
from ..relays import audit

HERE = Path(__file__).parent
PINS = (*audit.PINS, ("shuttle/L3-1240030/quiet", HERE.parent / "relays" / "held_l3"))
ROOTS = tuple(key.split("-")[1].split("/")[0] for key, _ in PINS)


def open_copy(root, receiver):
    root = Path(root)
    raw = (root / "manifest.json").read_bytes()
    matches = [(k, p) for k, p in PINS if (p / "manifest.json").read_bytes() == raw]
    if len(matches) != 1 or receiver not in (0, 1279):
        raise ValueError("unknown archive or receiver")
    key, pin = matches[0]
    seals = (pin / "receipts.json").read_bytes()
    if (root / "receipts.json").read_bytes() != seals:
        raise ValueError("wrong seals")
    case = json.loads(raw)["cases"][key]
    folder = root / key
    for name, digest in case["files"].items():
        if records.booking.digest(folder / name) != digest:
            raise ValueError("damaged archive")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as lab, np.load(folder / "versions.npz") as book:
        info, tape, hands, delivery = records.deliver(
            log, dict(lab), dict(book), receiver
        )
    if delivery not in json.loads(seals)[key] or delivery["receiver"] != receiver:
        raise ValueError("wrong receiver")
    if (
        "seed" in info
        or info["passes"] != case["writes"]
        or info["strict_repairs"] != case["strict"]
        or set(info["final_loads"]) != {1}
    ):
        raise ValueError("invalid settlement")
    return info, tape, hands, sha256(raw).hexdigest()
