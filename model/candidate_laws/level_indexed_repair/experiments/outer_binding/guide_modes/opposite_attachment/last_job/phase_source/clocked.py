"""Apply the existing two-clock instrument unchanged to the prepared door settings."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE / "acquire.py"))
instrument = run_path(str(HERE.parent / "reference/clock_transfer/acquire.py"))


def capture(n, mode):
    mount = instrument["LAB"]["mount"]

    def prepared(*args, **kwargs):
        original, *details = mount(*args, **kwargs)
        changed, _, _, _ = PREP["change"](original, mode, n)
        return changed, *details

    # Supply the tested input at the apparatus's sole mounting entry point.
    with patch.dict(instrument["LAB"], {"mount": prepared}):
        data = instrument["capture"](n, "neither")
        assert data == instrument["capture"](n, "neither", reverse=True)
        return data


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    path = HERE / "clocks.json.gz"
    runs = {
        n: {mode: capture(n, mode) for mode in ("long", "short")} for n in PREP["DOSES"]
    }
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced eight two-clock trials and both service enumerations.")
