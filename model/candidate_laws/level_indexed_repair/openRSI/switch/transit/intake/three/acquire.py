"""Measure only passive marks. Keep all payments from the previous comparison."""

from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MARK = run_path(str(HERE.parent / "marks.py"))
A, B = MARK["A"], MARK["B"]


def measure(priority, reverse, pair, reference):
    moved = ((46, 14, 1),)
    cases = {str(v): (*moved, (None, v, 1)) for v in (0, 5, 14)}
    result = {}
    for arm, tests in [(A, {"A": moved, **cases}), (B, {"B": moved})]:
        data = MARK["LAB"]["NATIVE"]["record"](
            reverse, priority, readers=pair, transfers=tests, arms=(arm,)
        )[arm]
        for name, record in data.items():
            result[name] = record.pop("front")
            assert record == {k: v for k, v in reference[name].items() if k != "front"}
    return result


def main():
    records = {}
    prior = json.loads(decompress((HERE.parent / "marks.json.gz").read_bytes()))
    for mode, reference in prior.items():
        priority = mode == "1"
        panels = {}
        for pair in [(110, 79), (108, 79), (108, 83), (108, 147)]:
            trial = measure(priority, False, pair, reference)
            assert trial == measure(priority, True, pair, reference)
            panels["-".join(map(str, pair))] = trial
            print(mode, pair, "all five purchases and both traversal checks pass")
        records[mode] = panels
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
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    main()
