"""Unmodified L1 starts reserved for testing the measured circulating current."""

from itertools import count, islice
import json
from pathlib import Path
import sys

import numpy as np

from .. import run, records

HERE = Path(__file__).parent


def starts():
    for seed in count(990001):
        draw = np.random.default_rng(seed).integers(7, size=80)
        if 0 < (draw == 0).sum() == (draw == 6).sum():
            yield 1, seed


if __name__ == "__main__":
    target = Path(sys.argv[2])
    run.run(
        Path(sys.argv[1]),
        target,
        list(islice(starts(), 16)),
        policies=("shuttle",),
        settings=("quiet",),
    )
    manifest = target / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["source_plan"] = records.booking.digest(HERE / "SOURCES_PLAN.md")
    manifest.write_text(json.dumps(data, indent=1) + "\n")
    receipts = {
        k: records.receive(target, k, pin)[-1] for k, pin in data["cases"].items()
    }
    (target / "receipts.json").write_text(json.dumps(receipts, indent=1) + "\n")
