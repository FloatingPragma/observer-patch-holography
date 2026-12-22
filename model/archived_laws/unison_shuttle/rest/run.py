"""Fresh complete neutral spheres on the native instruments alone."""

from itertools import count, islice
import json
from pathlib import Path
import sys
import numpy as np
from .. import run, records

HERE = Path(__file__).parent


def starts():
    for seed in count(910001):
        sample = np.random.default_rng(seed).integers(7, size=80)
        if 0 < (sample == 0).sum() == (sample == 6).sum():
            yield 1, seed


if __name__ == "__main__":
    out = Path(sys.argv[2])
    run.run(
        Path(sys.argv[1]),
        out,
        list(islice(starts(), 32)),
        policies=("shuttle",),
        settings=("quiet",),
    )
    target = out / "manifest.json"
    data = json.loads(target.read_bytes())
    data["rest_plan"] = records.booking.digest(HERE / "PLAN.md")
    target.write_text(json.dumps(data, indent=1) + "\n")
