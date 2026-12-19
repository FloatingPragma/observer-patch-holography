"""Certify both full deliveries, retain local reports and the measured field front."""

import json
from pathlib import Path
import sys
import numpy as np

from ...unison_shuttle import response
from ..clock_past.fresh import packet as baseline
from .fresh import local, receive, address
from .run import BASE, CASES, HERE, arms, pin, s

EPS = (0.0, 1.0e-12, 1.0e-7, 1.0e-5)
VIEW = HERE / "view"


def first(x):
    return np.where(x.any(0), 1 + x.argmax(0), 0).astype("<i2")


def extract(history):
    info, tape, sign = history
    _, _, gain, mesh = response.observed(info, tape)
    words = response.sphere._codes(info).reshape(1280, -1, 3).transpose(1, 0, 2)
    np.testing.assert_array_equal(s.law.trigger(words), sign != 0)
    data = {}
    for name, h in (("a", 0), ("b", 1279)):
        data.update({name + k: v for k, v in local(info, tape, h).items()})
        data.update(
            {
                name + "lab": tape["lab"][:, h],
                name + "word": words[:, h],
                name + "hand": sign[:, h],
            }
        )
    return data, words, gain.astype("i1"), mesh


def row(original, trial, key):
    t, h, j, _ = CASES[key] if key != "reply" else (174, 0, 256, None)
    return comparison(original, trial, t, h, j)


def comparison(original, trial, t, h, j):
    info, ref, sign = original
    head, meter, hand = trial
    for k in ("level", "faces", "neighbors", "partners", "initial_loads", "ballots"):
        if info[k] != head[k]:
            raise ValueError("changed preparation")
    n = min(len(sign), len(hand))
    for k in ref:
        np.testing.assert_array_equal(ref[k][: t - 1], meter[k][: t - 1])
    np.testing.assert_array_equal(hand[: t - 1], sign[: t - 1])
    e = address(info, h, j)
    x = ref["lo"][:n] > ref["hi"][:n]
    x[t - 1, e] = ~x[t - 1, e]
    np.testing.assert_array_equal(x, meter["lo"][:n] > meter["hi"][:n])
    for a, b in (("lo", "hi"), ("hi", "lo")):
        target = ref[a][t - 1].copy()
        target[e] = ref[b][t - 1, e]
        np.testing.assert_array_equal(meter[a][t - 1], target)

    data, words, gain, mesh = extract(trial)
    orig, codes, base, _ = extract(original)
    np.testing.assert_array_equal(words[: t - 1], codes[: t - 1])
    change = abs(ref["close"][:n] - meter["close"][:n])
    data["front"] = np.stack([first(change > v) for v in EPS])
    data["diff"] = gain[:n] - base[:n]
    data["changed"] = np.stack(
        [
            first(np.any(ref["lab"][:n] != meter["lab"][:n], axis=2)),
            first(np.any(words[:n] != codes[:n], axis=2)),
            first(abs(hand[:n]) != abs(sign[:n])),
            first(hand[:n] != sign[:n]),
        ]
    )
    # Independent new rows can introduce fresh sources anywhere. Check earlier
    # loop readings only where the previous transfers have not yet reached.
    reached = np.zeros(mesh.corners, bool)
    ends = np.array(
        [sorted(set(info["faces"][i]) & set(info["faces"][j])) for i, j in mesh.pair]
    )
    for label, delta in enumerate(data["diff"]):
        np.testing.assert_array_equal(
            ref["rate"][label, ~reached], meter["rate"][label, ~reached]
        )
        affected = reached[ends].any(1) | (delta != 0)
        if np.any(change[label, ~affected]):
            raise ValueError("closing outside transfer support")
        reached[ends[affected]] = True
    return orig, data


def write(root, training, dest):
    manifest = training / "manifest.json"
    meta = json.loads(manifest.read_bytes())
    if (
        s.digest(root / "manifest.json") != pin()["baseline"]
        or any(meta[k] != v for k, v in pin().items())
        or set(meta["cases"]) != set(arms())
    ):
        raise ValueError("wrong runs")
    original = receive(root, BASE)
    info, packet = baseline.load()
    if any(original[0][k] != v for k, v in info.items()):
        raise ValueError("wrong chart")
    np.testing.assert_array_equal(packet["sign"], original[-1])
    np.testing.assert_array_equal(packet["labels"], original[1]["lab"])
    np.testing.assert_array_equal(packet["words"], extract(original)[1])
    dest.mkdir(exist_ok=False, parents=True)
    (dest / "manifest.json").write_bytes(manifest.read_bytes())
    for k in CASES:
        key = f"{BASE}-{k}"
        if meta["cases"][key]["swaps"] != arms()[key][1]:
            raise ValueError("different arm")
        orig, delta = row(original, receive(training, key), k)
        np.savez_compressed(dest / (k + ".npz"), **delta)
        if k == "a6":
            np.savez_compressed(dest / "base.npz", **orig)
        print(k, flush=True)
    paths = sorted(dest.iterdir())
    (dest / "hashes.json").write_text(
        json.dumps({p.name: s.digest(p) for p in paths}, indent=1) + "\n"
    )


def load(view=VIEW):
    hashes = json.loads((view / "hashes.json").read_bytes())
    for name in ["manifest.json"] + [k + ".npz" for k in ["base", *CASES]]:
        if s.digest(view / name) != hashes[name]:
            raise ValueError("changed data")
    meta = json.loads((view / "manifest.json").read_bytes())
    if any(meta[k] != v for k, v in pin().items() if k != "numpy"):
        raise ValueError("different plan")
    data = {}
    for k in ["base", *CASES]:
        with np.load(view / (k + ".npz")) as a:
            data[k] = dict(a)
    return data, meta["cases"]


if __name__ == "__main__":
    write(*map(Path, sys.argv[1:]))
