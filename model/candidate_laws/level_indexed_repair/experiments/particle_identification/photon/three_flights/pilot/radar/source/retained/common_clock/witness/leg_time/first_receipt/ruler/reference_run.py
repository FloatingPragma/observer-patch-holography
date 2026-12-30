"""Replay the same two endpoint receipts with only their acknowledgements active."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "work_clock/load_test/acquire.py"))


def acquire():
    marks = (437, 617)
    usual, control = A["sample"]((), 2, False)
    actual, window = A["sample"](marks, 2, False)
    assert A["OLD"]["normalize"](actual, marks) == usual
    for width, reverse in ((2, True), (3, False), (3, True)):
        assert A["sample"](marks, width, reverse) == (actual, window)
    reference = A["OLD"]["CLOCK"]["G"]["load"](HERE / "feedback/period.json.gz")
    assert control == {u: w * 150 for u, w in reference.items()}
    changed = {u for u in window if window[u] != control.get(u)}
    assert changed == set(map(str, A["OLD"]["STATIONS"]))
    assert window["1932"] == control["1932"] and window["62737"] == control["62737"]
    return {u: window[u] for u in sorted(changed)}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "reference.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print("Two endpoint acknowledgements reproduce on both collars and orders.")
