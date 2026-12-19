"""Shared readings on every L3 booking in the December 19 settled release."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...unison import observer, versions
from .. import trial_booking
from . import active, records

PINS = json.loads((records.HERE / "pins.json").read_bytes())
KEYS = ("L3-1804", "L3-2804", "L3-3804", "L3-41004")


def read(root, name, key):
    path = root / name / key
    for f in ("home.json", "pass.npz", "versions.npz", "receipts.json"):
        if trial_booking.digest(path / f) != PINS[f"{name}/{key}/{f}"]:
            raise ValueError("archive file changed")
    receipt = json.loads((path / "receipts.json").read_bytes())
    log = json.loads((path / "home.json").read_bytes())
    with np.load(path / "pass.npz") as raw, np.load(path / "versions.npz") as book:
        data, history = dict(raw), dict(book)
    versions.audit(log, data, history)
    left, right = [
        observer.delivered(log, data, history, i, corner_bundle=True) for i in (0, 1279)
    ]
    info, tape, signs, _ = left
    if (
        "seed" in info
        or info != right[0]
        or receipt["receipts"] != [left[3], right[3]]
        or len(info["faces"]) != 1280
        or set(info["final_loads"]) >= {0, 2}
        or receipt["law"] != name
        or key != f"L3-{log['seed']}"
    ):
        raise ValueError("delivery mismatch")
    for col in tape:
        np.testing.assert_array_equal(tape[col], right[1][col])
    np.testing.assert_array_equal(signs, right[2])
    return info, tape, signs, receipt["receipts"]


def run(root):
    out = {"spindle": {}, "loom": {}}
    for key in KEYS:
        for arm in out:
            info, tape, signs, delivery = read(root, arm, key)
            if arm == "spindle":
                expected = info
                mask = signs != 0
            else:
                if (
                    expected != info
                    or PINS[f"spindle/{key}/pass.npz"] != PINS[f"loom/{key}/pass.npz"]
                ):
                    raise ValueError("different calibration")
                np.testing.assert_array_equal(signs != 0, mask)
            scores = active.inspect(info, tape, signs, arm == "spindle")
            out[arm][key] = dict(receipts=delivery, **scores)
            print(key, arm, scores["calibration"], flush=True)
    return dict(
        threshold=np.log(10 * 16 / 0.01),
        cases=out,
        groups={k: active.pool(z) for k, z in out.items()},
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    (records.HERE / "larger.json").write_text(
        json.dumps(run(p.parse_args().root), indent=1, allow_nan=False) + "\n"
    )
