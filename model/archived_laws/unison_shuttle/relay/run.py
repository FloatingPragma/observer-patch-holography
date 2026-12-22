"""Reset each arm to the same random start. No externally imposed field."""

import json
from pathlib import Path
import sys
from .. import run
from .prepare import HERE


def settings():
    trials = []
    for name, r in json.loads((HERE / "settings.json").read_bytes()).items():
        if not r:
            continue
        a, b = r["paths"]
        for mode, changes in [
            ("a", a["swaps"]),
            ("b", b["swaps"]),
            ("sham", sorted(a["swaps"] + [a["control"]])),
        ]:
            trials.append((2, int(name.split("-")[1]), mode, (r["write"], changes)))
    return trials


if __name__ == "__main__":
    run.run(Path(sys.argv[1]), Path(sys.argv[2]), [], interventions=settings())
