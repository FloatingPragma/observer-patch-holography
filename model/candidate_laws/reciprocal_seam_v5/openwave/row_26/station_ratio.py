"""Match an aperture slope to two station intervals without calibrating their common gain."""

import json
from hashlib import sha256
from itertools import product
from math import cos, log, pi, sqrt
from pathlib import Path

from . import enclosing as bank

BASE = Path(__file__).parent
PROJECTION = BASE / "station_input.json"
OUT = Path(__file__).with_suffix(".json")
SOURCE = BASE.parents[1] / "research/holography/common/settled/survival/relay.json"
PIN = "4616eea2c4d544985a37e23d84467b70c6154eeb2900e92d24b2fe841d666827"


def extract(path=SOURCE):
    doc = path.read_bytes()
    assert sha256(doc).hexdigest() == PIN
    d = json.loads(doc)
    cols = ("nominal_F", "corrected_H", "error_H")
    return {
        "source_sha256": PIN,
        "registration": d["registration"],
        "seed": d["seed"],
        "scale": d["stations"],
        "step": d["shift"],
        "source_per_route": d["source_per_route"],
        "failure": d["exception_bound"],
        "records": {
            k: {
                "sites": {i: {c: v[c] for c in cols} for i, v in row["sites"].items()},
                "intervals": [row[key] for key in ("inside", "outside")],
                "controls": row["controls"],
            }
            for k, row in d["channels"].items()
        },
    }


def gradient(record, start, end):
    a, b = (record["sites"][str(i)] for i in (start, end))
    f = b["nominal_F"] - a["nominal_F"]
    assert f > 0
    s = (a["corrected_H"] - b["corrected_H"]) / f
    w = (a["error_H"] + b["error_H"]) / f
    return s - w, s + w


def weight(rim, inverse):
    return (1 - bank.lapse(rim) * inverse) / rim


def spatial(data):
    trans, load = [data["records"][k] for k in ("transfer", "load")]
    inner = gradient(trans, 4, 8)
    outer = gradient(trans, 14, 18)
    added = gradient(load, 14, 18)
    core = (1, 1 / cos(pi / (2 * data["scale"])))

    def ratio(it, ot, ol, h):
        g = weight(bank.RIMS[0], sqrt(2))
        return ((weight(bank.RIMS[0], h) - g) * it + g * ot) / ol

    assert min(added) > 0
    vals = [ratio(*v) for v in product(inner, outer, added, core)]
    alternatives = {}
    for mode, t in trans["controls"].items():
        z = load["controls"][mode][1]
        alternatives[mode] = [ratio(*t, z, h) for h in core]
    return {"interval": [min(vals), max(vals)], "designs": alternatives}


def entropy(data, reader, stat):
    first = data["stations"][0]
    dec = first["transfer"][reader]
    if stat == "bits":
        a = dec["bits"]
        error = 3 * 0.67 * bank.PUBLIC / (log(2) * bank.H)
    else:
        assert stat == "active"
        a = (dec["banks"][0]["public"][2] - dec["banks"][1]["public"][2]) / (
            4 * bank.N * bank.H
        )
        error = bank.PUBLIC / bank.H
    for route in first["calibration"]["routes"]:
        u, v, w = route["band"]
        error += max(w - v, v - u) / 2
    error += 1 / bank.DEN
    b = data["estimates"]["load"][reader][stat]["intercept"]
    width = sum(data["errors"][key]["intercept"] for key in (stat, "calibration"))
    assert b > width and a > error
    return {
        "value": a / b,
        "interval": [(a - error) / (b + width), (a + error) / (b - width)],
    }


def run():
    reg = json.loads(bank.OUT.read_bytes())
    lab = json.loads(PROJECTION.read_bytes())
    assert lab["source_sha256"] == PIN
    for k in ("manifest", "extract"):
        assert reg[k] == lab["registration"][k]
    assert lab["step"] == bank.H and lab["scale"] == 24
    return {
        "spatial": spatial(lab),
        "reports": {
            q: {s: entropy(reg, q, s) for s in ("bits", "active")}
            for q in ("clock", "offset")
        },
        "joint_failure_bound": reg["errors"]["failure"] + lab["failure"],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
