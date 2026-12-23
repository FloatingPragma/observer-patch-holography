"""Repeat only the absolute count on untouched preparations."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import audit, replay
from .generate import REPLICATION, HERE, REVISION


def count(root):
    saved = json.loads((HERE / "measured.json").read_bytes())
    digest = sha256(
        (root / "projection/overlay/docs/kernel/weave.js").read_bytes()
    ).hexdigest()
    if digest != saved["memory"] or saved["ldc"] != REVISION:
        raise ValueError("different kernel")
    ledger = {}
    omitted = []
    values = []
    worst = 0.0
    total = 0
    for key in REPLICATION:
        ledger[key], data = replay.panel.receive(root / "projection", key)
        info = data[0]
        if "seed" in info or set(info["final_loads"]) >= {0, 2}:
            raise ValueError("seed leak or absent consent")
        total += info["passes"]
        if info["passes"] < 2:
            omitted.append(key)
            continue
        _, _, errors, actual = audit.check({"projection": data})
        worst = max(worst, *errors)
        values.append(actual)
    prob, y = (np.concatenate(col) for col in zip(*values, strict=True))
    manifest = (json.dumps(ledger, sort_keys=True, indent=2) + "\n").encode()
    (root / "projection/manifest.json").write_bytes(manifest)
    shift = float((y - prob).mean())
    pad = float(np.sqrt(np.log(200) / (2 * len(prob))))
    return dict(
        revision=REVISION,
        memory=digest,
        pin=sha256(manifest).hexdigest(),
        bookings=len(ledger),
        omitted=omitted,
        reports=total,
        readings=len(prob),
        worst=worst,
        count=audit.tail(prob, y.sum()),
        difference=shift,
        interval=[shift - pad, shift + pad],
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    print(json.dumps(count(opt.root), indent=2, allow_nan=False))
