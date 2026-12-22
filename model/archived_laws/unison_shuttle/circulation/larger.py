"""One held Shuttle sphere. Keep both delivered copies and the full archive."""

import json
from pathlib import Path
import sys

from .. import run, records

HERE = Path(__file__).parent
KEY = "shuttle/L3-717002/quiet"


def execute(repo, target):
    run.run(repo, target, [(3, 717002)], policies=("shuttle",), settings=("quiet",))
    manifest = target / "manifest.json"
    data = json.loads(manifest.read_bytes())
    data["joint_plan"] = records.booking.digest(HERE / "L3_PLAN.md")
    manifest.write_text(json.dumps(data, indent=1) + "\n")
    seal = records.receive(target, KEY, data["cases"][KEY])[-1]
    (target / "receipts.json").write_text(json.dumps({KEY: seal}, indent=1) + "\n")


if __name__ == "__main__":
    execute(Path(sys.argv[1]), Path(sys.argv[2]))
