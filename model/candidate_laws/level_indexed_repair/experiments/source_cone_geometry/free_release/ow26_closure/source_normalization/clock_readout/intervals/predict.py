"""Forecast the new paths from the existing surveys, before acquiring them."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
W = LAB["W"]
LAST = 75


def digest(paths):
    rows = [(k, i, paths[k, i]) for k, i in sorted(paths)]
    return sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


def predict():
    chart = LAB["calibration"]()
    early = LAB["load"](HERE.parent / "sealed.json.gz")
    menu = LAB["build"]()
    pred = {}
    for key, case in early["cases"].items():
        readings = LAB["amounts"](case["readings"], early["roster"])
        filled, advance, *_ = menu[readings]
        stock, offset, _, _ = LAB["pulse"](chart, filled, advance)
        for i in range(1, LAST+1):
            pairs = LAB["admission"](chart, stock, offset, W)
            if i <= 17:
                LAB["verify_path"](pairs, case["shots"][i-1], early["roster"])
            pred[key, i] = (W, *(v for _, v in pairs))
    return pred


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    paths = predict()
    print(len(paths), digest(paths))
    print(sum(len(p)-1 for p in paths.values()), sum(p[1:].count(W) for p in paths.values()))
