"""One new Collider settlement with the detector and profile predictions frozen."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .. import run, records
from . import early, front, drive

HERE = drive.HERE
KEY = "shuttle/L3-1130007/quiet"
PINS = (
    "FRESH_PLAN.md",
    "EARLY_PLAN.md",
    "FRONT_PLAN.md",
    "front.json",
    "drive.py",
    "beacon.py",
    "early.py",
    "front.py",
    "fresh.py",
)


def pins():
    return {name: sha256((HERE / name).read_bytes()).hexdigest() for name in PINS}


def generate(repo, root):
    locked = pins()
    for seed in range(1130001, 1130008):
        v = np.random.default_rng(seed).integers(7, size=1280)
        if (v == 0).sum() == (v == 6).sum() > 0:
            break
    assert seed == 1130007 and (v == 0).sum() == 183
    run.run(repo, root, [(3, seed)], policies=("shuttle",), settings=("quiet",))
    manifest = root / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["frozen"] = locked
    manifest.write_text(json.dumps(data, indent=1) + "\n")
    seals = records.receive(root, KEY, data["cases"][KEY])[-1]
    (root / "receipts.json").write_text(json.dumps({KEY: seals}, indent=1) + "\n")


def fixed(target, params):
    d, delta = target
    predicted = {k: front.curve(d[k.split("_")[0]], params[k]) for k in front.RULES}
    risk = {k: float(np.mean((delta**2 - 3 - y) ** 2)) for k, y in predicted.items()}
    tests = [
        dict(a=a, b=b, **front.distinguish(predicted[a], predicted[b], delta))
        for a, b in front.combinations(front.RULES, 2)
    ]
    return dict(loss=risk, tests=tests)


def score(root):
    info = json.loads((root / "manifest.json").read_bytes())
    if info["frozen"] != pins():
        raise ValueError("changed forecast")
    data = json.loads((HERE / "front.json").read_bytes())
    src, details, ad, y = early.read(root, 0)
    src2, again, ad2, y2 = early.read(root, 1279)
    assert details == again
    for a, b in zip(ad + y, ad2 + y2, strict=True):
        np.testing.assert_array_equal(a, b)
    pred, c = early.predict(src, details, ad, False)
    independent, d = early.predict(src2, again, ad2, True)
    assert c == d
    out = dict(**details, cone_checks=c, rows=early.compare([pred, independent], y, ad))
    for i, (key, distances) in enumerate(
        zip(("electric", "loop"), front.distances(src, ad), strict=True)
    ):
        diff = float(
            np.linalg.norm((pred["omit"][i] - independent["omit"][i]).ravel())
            / np.sqrt(3)
        )
        assert diff < 0.1
        delta = (y[i] - pred["omit"][i]).reshape(64, -1)
        target = (
            {k: v if i == 0 else np.repeat(v, 4) for k, v in distances.items()},
            delta,
        )
        out[key + "_profile"] = dict(gap=diff, **fixed(target, data[key]["fits"]))
    return out


if __name__ == "__main__":
    if len(sys.argv) == 3:
        generate(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(score(Path(sys.argv[1])), indent=1, allow_nan=False))
