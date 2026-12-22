"""Independent L3 replication with fixed field, hand and response comparisons."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import run, records
from . import hand, joint, larger, mixed, sign

HERE = larger.HERE
KEY = "shuttle/L3-818010/quiet"


def generate(repo, root):
    for seed in range(818001, 818011):
        x = np.random.default_rng(seed).integers(7, size=1280)
        if (x == 0).sum() == (x == 6).sum() > 0:
            break
    assert seed == 818010 and (x == 0).sum() == 166
    digest = records.booking.digest(HERE / "REPEAT_PLAN.md")
    run.run(repo, root, [(3, seed)], policies=("shuttle",), settings=("quiet",))
    m = root / "manifest.json"
    data = json.loads(m.read_bytes())
    data["repeat_plan"] = digest
    m.write_text(json.dumps(data, indent=1) + "\n")
    seal = records.receive(root, KEY, data["cases"][KEY])[-1]
    (root / "receipts.json").write_text(json.dumps({KEY: seal}, indent=1) + "\n")


def open_inbox(root, home):
    m = root / "manifest.json"
    meta = json.loads(m.read_bytes())
    if meta["repeat_plan"] != records.booking.digest(HERE / "REPEAT_PLAN.md"):
        raise ValueError("changed plan")
    folder = root / KEY
    for name, digest in meta["cases"][KEY]["files"].items():
        if records.booking.digest(folder / name) != digest:
            raise ValueError("changed input")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as tape, np.load(folder / "versions.npz") as book:
        info, seen, hands, seal = records.deliver(log, dict(tape), dict(book), home)
    if seal not in json.loads((root / "receipts.json").read_bytes())[KEY]:
        raise ValueError("different delivery")
    return info, seen, hands


def measure(root):
    info, tape, hands = open_inbox(root, 0)
    k = tape["rate"][:, :, 0] * (2 / 15) + tape["rate"][:, :, 2] * (3 / 10)
    return dict(
        manifest=records.booking.digest(root / "manifest.json"),
        key=KEY,
        degrees=sign.topology(info),
        mixed=mixed.compare(k),
        hand=hand.examine(info, tape, hands),
        field=joint.decode(info, tape),
    )


if __name__ == "__main__":
    if len(sys.argv) == 3:
        generate(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(measure(Path(sys.argv[1])), indent=1, allow_nan=False))
