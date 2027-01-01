"""Check the marks from 75 on both traversals and both priorities at 27."""

from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
A = LAB["ARM"]
B = run_path(str(LAB["LOOPS"] / "source.py"))["B"]
EXPECTED = {"A": [80, 82], "0": [78, 81], "5": [79, 81], "14": [76, 81], "B": [78, 80]}


def purchase(reverse, priority):
    moved = ((46, 14, 1),)
    tests = {str(v): (*moved, (None, v, 1)) for v in (0, 5, 14)}
    trials = {}
    for arm, batch in [(A, {"A": moved, **tests}), (B, {"B": moved})]:
        trials.update(
            LAB["NATIVE"]["record"](
                reverse, priority, readers=(110, 75), transfers=batch, arms=(arm,)
            )[arm]
        )
    return trials


def main():
    records = {}
    for priority in (False, True):
        trial = purchase(False, priority)
        assert trial == purchase(True, priority)
        seen = {k: x["front"]["110"][13:15] for k, x in trial.items()}
        print(priority, seen)
        assert seen == EXPECTED
        records[str(int(priority))] = trial
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "marks.json.gz"
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(raw)
    assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive once.")
    main()
