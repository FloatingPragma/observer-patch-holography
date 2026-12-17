"""Open the labels after prediction. Compare fresh counts and earlier colour ranges."""

import json
from math import exp

import numpy as np

from .compass_map import GRAM
from .compass_motion import DS, square
from .registration import HERE, digest


def ranges(keys, lab, readings):
    xyz = np.array(lab["sites"])
    words = np.array(lab["words"])
    errors = []
    for path, row in readings.items():
        if path[0] == path[-1]:
            continue
        i, j = keys.index(path[0]), keys.index(path[-1])
        prediction = np.sum((xyz[i] - xyz[j]) ** 2)
        for direction in ("P_side", "T_side"):
            e = abs(square(row[direction]) - prediction)
            assert e < GRAM * np.sum((words[i] - words[j]) ** 2) + DS
            errors.append(e)
    assert len(errors) == 72
    return max(errors)


def make():
    files = [
        HERE / (f + ".json")
        for f in ("home_unknown", "home_atlas", "home_checks", "compass_ranges")
    ]
    observed, atlas, check, previous = [json.loads(p.read_bytes()) for p in files]
    assert atlas["inputs"][files[0].name] == digest(files[0])
    assert check["prediction"] == digest(files[1])
    assert len({d["manifest_sha256"] for d in (observed, atlas, check, previous)}) == 1
    a, b = check["keys"]["A"], check["keys"]["B"]
    assert "".join(b["abcdefghi".index(k)] for k in atlas["agreement"]["matches"]) == a
    assert check["age"]["B"] - check["age"]["A"] == atlas["agreement"]["delay"]
    sites = check["stations"]
    n = check["attempts"]
    assert n == 2**52 and observed["shots"] == 2**60
    terminals = np.array([check["terminal"][k] for k in sites]).T / n
    watched = np.zeros_like(terminals)
    paths = []
    for i, k in enumerate(sites):
        for path, c in check["routes"][k].items():
            assert path[0] == k and len(path) == 6 and c > 0
            j = sites.index(path[-1])
            assert not watched[j, i]
            paths.append(path)
            watched[j, i] = c / n
    assert np.allclose(watched.sum(axis=0), 1)
    assert [w for w in paths if w[0] + w[-1] == "PT"] == ["PPVXTT"]
    one = abs(watched - terminals).max()
    assert one < 1.4e-7
    two = abs(np.diff(np.array(check["twice"]) / n, axis=0)).max()
    assert two > 0.10
    results = {}
    for team, lab in atlas["receivers"].items():
        key = check["keys"][team]
        assert key["abcdefghi".index(lab["clock"]["outlet"])] == "H"
        idx = [key.index(j) for j in sites]
        transfer = np.array(lab["transfer"])[np.ix_(idx, idx)]
        free = np.max(abs(terminals - transfer))
        inspected = np.max(abs(watched - transfer))
        assert max(free, inspected) < 7e-8
        predictions = {}
        for tag, rows in check["checks"].items():
            q = lab["forecast"][tag]["frequency"]
            p = np.array([q[i - check["age"][team]] for i in atlas["checks"]])[:, idx]
            predictions[tag] = abs(np.array(rows) / n - p).max()
        assert max(predictions.values()) < lab["probability_error"] + 7e-8
        counts = observed["receivers"][team]
        contrast = abs(np.array(counts["6"]) - counts["7"]) / observed["shots"]
        results[team] = {
            "free": free,
            "inspected": inspected,
            "held_out": predictions,
            "squared_ranges": ranges(key, lab, previous["routes"]["X"]),
            "twin_contrast": contrast.max(),
            "setting": int(np.argmax(contrast)),
        }
    twin = abs(np.array(check["checks"]["6"]) - check["checks"]["7"]) / n
    return {
        "manifest_sha256": atlas["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in files},
        "binary_tail": 2560 * exp(-2 * 2**60 * (5.5e-9 - 1e-12) ** 2),
        "multinomial_tail": 1200 * exp(-2 * 2**52 * (7e-8 - 1e-12) ** 2),
        "passages": len(paths),
        "monitored_gap": one,
        "second_return_control": two,
        "watched_PT": watched[-1, 0],
        "terminal_PT": terminals[-1, 0],
        "stationary_control": {k: twin[:, sites.index(k)].tolist() for k in "PTX"},
        "receivers": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
