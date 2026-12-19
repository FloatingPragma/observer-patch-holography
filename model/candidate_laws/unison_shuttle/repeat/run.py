"""Unmodified random openings and no interventions, including during launch."""

import json
from pathlib import Path
import sys
from .. import run, records

HERE = Path(__file__).parent
SEEDS = tuple(range(580347, 604347, 1000))

if __name__ == "__main__":
    out = Path(sys.argv[2])
    run.run(
        Path(sys.argv[1]),
        out,
        [(2, s) for s in SEEDS],
        policies=("shuttle",),
        settings=("quiet",),
    )
    manifest = out / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["repeat_plan"] = records.booking.digest(HERE / "PLAN.md")
    manifest.write_text(json.dumps(data, indent=1) + "\n")
