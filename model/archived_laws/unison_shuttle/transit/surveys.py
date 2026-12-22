"""Read an original L3 delivery by its pinned manifest, one receiver at a time."""

import json
from pathlib import Path

import numpy as np

from .. import records
from ..circulation import larger, replicate
from ..propagation import before, held

HERE = Path(__file__).parent
ARCHIVES = (
    (larger.KEY, larger.HERE / "level3"),
    (replicate.KEY, larger.HERE / "level3_repeat"),
    (held.KEY, held.HERE / "held_l3"),
    (before.KEY, before.HERE / "before_l3"),
)


def open_survey(root: Path, receiver: int, *, with_hands=False):
    root = Path(root)
    manifest = (root / "manifest.json").read_bytes()
    # The original four-survey panel remains fixed. Admit the separately
    # registered prospective arrival test without adding a training record.
    separate = ("shuttle/L3-1130007/quiet", HERE.parent / "beacon" / "fresh_l3")
    for key, pin in (*ARCHIVES, separate):
        if (pin / "manifest.json").read_bytes() == manifest:
            break
    else:
        raise ValueError("unknown L3 archive")
    if (pin / "receipts.json").read_bytes() != (root / "receipts.json").read_bytes():
        raise ValueError("unexpected receipts")
    targets = json.loads((pin / "receipts.json").read_bytes())[key]
    folder = root / key
    case = json.loads(manifest)["cases"][key]
    for name, digest in case["files"].items():
        if records.booking.digest(folder / name) != digest:
            raise ValueError("damaged delivery")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as tape, np.load(folder / "versions.npz") as book:
        info, meters, hands, receipt = records.deliver(
            log, dict(tape), dict(book), receiver
        )
    if receipt not in targets or info["passes"] != case["writes"] or "seed" in info:
        raise ValueError("failed delivery")
    if info["strict_repairs"] != case["strict"] or set(info["final_loads"]) != {1}:
        raise ValueError("wrong settlement")
    result = info, meters, records.booking.digest(root / "manifest.json")
    # Only active hand signs in the shared delivery. Seal signs are private.
    return (*result, hands) if with_hands else result
