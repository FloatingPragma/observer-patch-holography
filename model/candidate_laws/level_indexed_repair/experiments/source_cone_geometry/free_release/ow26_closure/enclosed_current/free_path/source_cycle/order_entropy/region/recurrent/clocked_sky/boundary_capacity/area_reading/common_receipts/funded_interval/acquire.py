"""Perform every warm-up, initial query, grouped interval and final query on one native bank."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ENGINE = run_path(str(HERE.parent / "acquire.py"))["BANK"]
QUERY = [0] * 6


def acquire():
    register = json.loads((HERE / "forecast.json").read_text())
    result = {}
    warm = len(register["warm"])
    for name, case in register["cases"].items():
        bank = ENGINE["acquire"]([*register["warm"], *QUERY, *case["donors"], *QUERY])
        # Compare the entire prospective centre words before using any blind decoder.
        length = len(case["donors"])
        cuts = [bank["cuts"][i-1] for i in (warm, warm+6, warm+6+length, warm+12+length)]
        word = bytes.fromhex(bank["books"][0])
        for label, lo, hi in zip(("initialQuery", "interval", "finalQuery"), cuts[:-1], cuts[1:]):
            assert word[lo[0]:hi[0]].hex() == case[label]
        issue_counts = []
        for index, tape in enumerate(bank["books"]):
            group = bytes.fromhex(tape)[cuts[1][index]:cuts[2][index]]
            issue_counts.append(sum(op < 3 for op in group))
        assert issue_counts == case["issues"]
        result[name] = bank
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates the native archive only once.")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "grouped-books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced both native restoring queries around every grouped interval.")
