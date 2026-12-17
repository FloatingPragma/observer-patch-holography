"""Score both the six-alternative dictionary and the nine-site first detections."""

import json
from math import exp

import numpy as np

from .port_prediction import EPS, signed
from .registration import HERE, digest


def compare(first, other, read):
    errors = []
    checks = []
    for name, values in first["predictions"].items():
        p = abs(np.array(values["peer"]) - signed(other["blind"][name]))
        a = abs(np.array(values["free"]) - (signed(read["answers"][name]) + 1) / 2)
        assert np.all(p < values["peer_budget"]) and np.all(a < values["free_budget"])
        errors.extend(a.ravel())
        checks.extend(p)
    return {
        "free_count": len(errors),
        "free_error": max(errors),
        "peer_count": len(checks),
        "peer_error": max(checks),
    }


def report(d, b):
    total = []
    for name, arr in d.items():
        y = (signed(b["observations"][name]) + 1) / 2
        total.extend(abs(np.array(arr) - y).ravel())
    return {"counts": len(total), "max_error": max(total)}


def make():
    paths = [
        HERE / (f + ".json")
        for f in (
            "port_patch",
            "port_dictionary",
            "port_plain",
            "patch_arrivals",
            "patch_transfer",
            "patch_release",
        )
    ]
    a, b, c, d, e, f = [json.loads(x.read_bytes()) for x in paths]
    assert len({x["manifest_sha256"] for x in (a, b, c, d, e, f)}) == 1
    assert (
        digest(paths[0]) == b["patch_sha256"]
        and digest(paths[1]) == c["prediction_sha256"]
    )
    assert (
        digest(paths[3]) == e["input_sha256"]
        and digest(paths[4]) == f["prediction_sha256"]
    )
    assert e["sweeps"] == f["sweeps"] == [0, 1, 2, 3, 5, 8]
    assert c["stops"] == [0, 1, 2, 3, 6, 13]
    six = {i: compare(b["teams"][i], a["teams"][j], c) for i, j in ("PT", "TP")}
    nine = {i: report(p, f) for i, p in e["predictions"].items()}
    nine["alternate"] = report(e["one_patch_alternative"], f)
    for t in ("KHZ", "VWT"):
        twins = d["teams"][t]["unknown"]
        h, k = [(signed(twins[t + sign]) + 1) / 2 for sign in "+-"]
        nine[t]["same_arrivals"] = abs(h[:9] - k[:9]).max()
        nine[t]["phase_gap"] = abs(h[9] - k[9])
        nine[t]["release_P"] = [
            f["observations"][t + sign][0][0] / 2**66 for sign in "+-"
        ]
    return {
        "manifest_sha256": e["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in paths},
        "six": six,
        "free_V_at_13": [c["answers"][s][-1][2] / 2**66 for s in "AB"],
        "nine": nine,
        "H_at_5": [
            f["observations"]["KHZ-"][4][5] / 2**66,
            e["one_patch_alternative"]["KHZ-"][4][5],
        ],
        "large_sample_failure": 2
        * (8500 + 3080 + 432 + 2187 + 162 + 1134 + 378)
        * exp(-(2**65) * (EPS - 2e-12) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
