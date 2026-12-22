"""Evaluate the sealed releases, keeping each instrument and hand separate."""

from functools import partial
from pathlib import Path
from hashlib import sha256
import json
import sys
from ..unison_return_field.replay import delivered
from .law import LAWS, settings
from .pressure import read
from .weigh import prepare, weigh


def report(root, mode):
    root = root / mode
    data = {}
    for panel in ("pilot", "test"):
        results = {}
        for name in ("spindle", "loom"):
            raw = (root / panel / name / "manifest.json").read_bytes()
            print(panel, name, sha256(raw).hexdigest(), flush=True)
        for name, key, spec, a, b in delivered(
            root / panel, LAWS[mode], settings(panel), partial(read, mode=mode)
        ):
            results[name + key] = a
            print(name, key, a["flow"], a["counts"], flush=True)
        data[panel] = results
    if mode == "isolated":
        prepared = prepare(data["pilot"])
        data["calibration"] = {
            hand + "_" + arm: [x.values() for x in z]
            for (hand, arm), z in prepared.items()
        }
        weights = {}
        for name, key, spec, a, b in delivered(
            root / "test",
            LAWS[mode],
            settings("test"),
            partial(weigh, prepared=prepared),
        ):
            weights[name + key] = a
            print(name, key, a["counts"], flush=True)
        data["weights"] = weights
    (root / "readings.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    report(Path(sys.argv[1]), sys.argv[2])
