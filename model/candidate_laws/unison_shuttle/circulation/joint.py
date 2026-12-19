"""The two readings on a common history. Never pool observations across starts."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import records
from . import compact, larger, sources, volume

ALPHA = 0.01 / 15


def decode(info, tape):
    if "seed" in info or len(info["faces"]) != 1280 or info["stop_flags"][-1] != 0:
        raise ValueError("expected complete neutral L3 survey")
    return dict(
        writes=info["passes"],
        sources=sources.gains(info, tape, ALPHA, 1, info["passes"]),
        phase=compact.combine([compact.pairs(info, tape)]),
        limit=np.sqrt(2 * np.log(2 / ALPHA)),
    )


def run(root):
    manifest = root / "manifest.json"
    meta = json.loads(manifest.read_bytes())
    if meta["joint_plan"] != records.booking.digest(larger.HERE / "L3_PLAN.md"):
        raise ValueError("changed plan")
    pin = meta["cases"][larger.KEY]
    info, tape = volume.inbox(larger.KEY, pin, root)
    return dict(
        manifest=records.booking.digest(manifest),
        key=larger.KEY,
        reading=decode(info, tape),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
