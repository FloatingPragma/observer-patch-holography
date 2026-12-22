"""One new execution, with a fixed four-write comparison for origin zero."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from .. import run, records
from . import home

HERE = home.HERE
PINS = ("BEFORE_PLAN.md", "HOME_PLAN.md", "home.py", "before.py")
KEY = "shuttle/L3-1020040/quiet"
Z = norm.isf(0.01 / 8)


def pins():
    return {n: records.booking.digest(HERE / n) for n in PINS}


def generate(repo, root):
    frozen = pins()
    for seed in range(1020001, 1020041):
        v = np.random.default_rng(seed).integers(7, size=1280)
        if (v == 0).sum() == (v == 6).sum() > 0:
            break
    assert seed == 1020040 and (v == 0).sum() == 188
    run.run(repo, root, [(3, seed)], policies=("shuttle",), settings=("quiet",))
    manifest = root / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["frozen"] = frozen
    manifest.write_text(json.dumps(data, indent=1) + "\n")
    seals = records.receive(root, KEY, data["cases"][KEY])[-1]
    (root / "receipts.json").write_text(json.dumps({KEY: seals}, indent=1) + "\n")


def check(root):
    pin = HERE / "before_l3"
    if pins() != json.loads((pin / "manifest.json").read_bytes())["frozen"]:
        raise ValueError("changed calculation")
    digest, owner = home.extract(root, KEY, pin)
    f, idle, kick, impulse = home.channels(owner)
    n = len(f)
    out = dict(manifest=digest, writes=n, cutoff=Z, gain=home.GAIN, rows=[])
    if n < 69:
        return out
    w = home.weights(owner["close"], f)["raw"][: n - 68]
    y = (owner["lo"] + owner["hi"]) / 2
    chosen = np.lib.stride_tricks.sliding_window_view(idle[64:-1], 4).all(1)
    for quiet in (False, True):
        valid = chosen if quiet else np.ones_like(chosen)
        row = home.panel(w, 4, valid, y, f, kick, impulse)
        for k in ("magnetic", "electric"):
            meter = row[k]
            a = home.GAIN
            meter["gain"] = 2 * a * meter["contrast"] - a**2 * row["norm"]
            meter["width"] = 2 * a * Z * meter["se"]
        out["rows"].append(dict(h=4, weight="raw", quiet=quiet, **row))
    return out


if __name__ == "__main__":
    if len(sys.argv) == 3:
        generate(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(check(Path(sys.argv[1])), indent=1, allow_nan=False))
