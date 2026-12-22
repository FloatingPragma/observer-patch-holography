"""A single prospectively specified full Shuttle execution and sealed exit test."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from .. import records, run
from . import audit_exit, exit, initial, odds, verify, weight
from .read import HERE

KEY = "shuttle/L3-1240030/quiet"
FILES = (
    "HELD_PLAN.md",
    "WEIGHT_PLAN.md",
    "ODDS_PLAN.md",
    "EXIT_PLAN.md",
    "weight.json",
    "held.py",
    "weight.py",
    "odds.py",
    "exit.py",
    "audit_exit.py",
    "initial.py",
    "verify.py",
    "../records.py",
    "../law.py",
    "../run.py",
)


def frozen():
    return {name: sha256((HERE / name).read_bytes()).hexdigest() for name in FILES}


def generate(repo, root):
    pins = frozen()
    for seed in range(1240001, 1240031):
        v = np.random.default_rng(seed).integers(7, size=1280)
        if (v == 0).sum() == (v == 6).sum() > 0:
            break
    assert seed == 1240030 and (v == 0).sum() == (v == 6).sum() == 179
    print(pins, flush=True)
    run.run(repo, root, [(3, seed)], policies=("shuttle",), settings=("quiet",))
    manifest = root / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["frozen"] = pins
    manifest.write_text(json.dumps(data, indent=1) + "\n")
    seals = records.receive(root, KEY, data["cases"][KEY])[-1]
    (root / "receipts.json").write_text(json.dumps({KEY: seals}, indent=1) + "\n")


def score(d):
    return dict(
        cutoff=float(np.log(1400)),
        normal=float(norm.isf(0.005 / 14)),
        wide=weight.score(d),
        calibrated={k: odds.one(d, d[k]) for k in ("actual", "winner")},
    )


def measure(root, output=None):
    manifest = (root / "manifest.json").read_bytes()
    data = json.loads(manifest)
    assert data["frozen"] == frozen()
    info, tape, _, seals = records.receive(root, KEY, data["cases"][KEY])
    assert {KEY: seals} == json.loads((root / "receipts.json").read_bytes())
    assert set(info["final_loads"]) == {1} and "seed" not in info
    d = exit.extract(info, tape)
    margins = initial.margins(info, tape, d)
    err = verify.check_exits(d, audit_exit.extract(info, tape))
    if output is not None:
        np.savez_compressed(output, **d)
    return dict(
        manifest=sha256(manifest).hexdigest(),
        digest=exit.digest(d),
        margins=margins,
        max_error=err,
        scores=score(d),
    )


if __name__ == "__main__":
    if sys.argv[1] == "generate":
        generate(*map(Path, sys.argv[2:]))
    else:
        print(json.dumps(measure(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
