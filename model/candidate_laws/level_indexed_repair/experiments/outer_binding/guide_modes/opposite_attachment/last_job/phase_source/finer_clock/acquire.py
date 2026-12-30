"""Run the published shared-start instrument, changing only 195's pilot cadence."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "clocked.py"))
CLOCK = OLD["instrument"]
P, Q = 195, 240


def capture(dose):
    old_mount = CLOCK["LAB"]["mount"]

    def mount(*args, **kwargs):
        bank, *details = old_mount(*args, **kwargs)
        bank, _, _, _ = OLD["PREP"]["change"](bank, "short", dose)
        # Reserve room for 55 additional grants. The pilot pays only when
        # the published clock programme issues a native purchase.
        return CLOCK["G"]["reserve"](bank, {P: 55}), *details

    assert CLOCK["CLOCK_PERIOD"] == {P: 3, Q: 4}
    with (
        patch.dict(CLOCK["LAB"], {"mount": mount}),
        patch.dict(CLOCK["CLOCK_PERIOD"], {P: 2}),
    ):
        ordinary = CLOCK["capture"](dose, "neither")
        assert CLOCK["capture"](dose, "neither", reverse=True) == ordinary
    return ordinary


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a new archive.")
    controls = json.loads(
        gzip.decompress((HERE.parent / "clocks.json.gz").read_bytes())
    )
    results = {}
    for dose in (356, 358):
        assert OLD["capture"](dose, "short") == controls[str(dose)]["short"]
        results[str(dose)] = capture(dose)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both finer-clock releases reproduce, with the archived 3/4 controls and reversed enumeration."
    )
