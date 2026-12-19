"""One prospectively reserved complete neutral sphere, through both deliveries."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import run, records
from . import read

HERE = read.HERE
KEY = "shuttle/L3-919006/quiet"
PINS = ("HELD_PLAN.md", "LOCAL_PLAN.md", "local.py", "read.py")


def generate(repo, root):
    for seed in range(919001, 919007):
        vals = np.random.default_rng(seed).integers(7, size=1280)
        if (vals == 0).sum() == (vals == 6).sum() > 0:
            break
    assert seed == 919006 and (vals == 0).sum() == 187
    initial = {n: records.booking.digest(HERE / n) for n in PINS}
    run.run(repo, root, [(3, seed)], policies=("shuttle",), settings=("quiet",))
    manifest = root / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["frozen"] = initial
    manifest.write_text(json.dumps(data, indent=1) + "\n")
    seals = records.receive(root, KEY, data["cases"][KEY])[-1]
    (root / "receipts.json").write_text(json.dumps({KEY: seals}, indent=1) + "\n")


def inbox(root, who):
    for name in ("manifest.json", "receipts.json"):
        if (root / name).read_bytes() != (HERE / "held_l3" / name).read_bytes():
            raise ValueError("wrong held delivery")
    manifest = root / "manifest.json"
    data = json.loads(manifest.read_bytes())
    if {n: records.booking.digest(HERE / n) for n in PINS} != data["frozen"]:
        raise ValueError("changed forecast")
    folder = root / KEY
    for name, digest in data["cases"][KEY]["files"].items():
        if records.booking.digest(folder / name) != digest:
            raise ValueError("changed history")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as t, np.load(folder / "versions.npz") as v:
        info, tape, _, seal = records.deliver(log, dict(t), dict(v), who)
    if seal not in json.loads((root / "receipts.json").read_bytes())[KEY]:
        raise ValueError("changed receipt")
    return info, tape


if __name__ == "__main__":
    generate(*map(Path, sys.argv[1:]))
