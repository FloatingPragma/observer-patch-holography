"""Admit a funded pulse using observer 0's placement word and sixth local record."""
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
rig = run_path(str(HERE.parents[2] / "acquire.py"))
GATES = ("peer-stamp", "fifth-receipt", "remainder")


def choose(words, sixth):
    if len(words) == 15:
        if words[4] & 7 == 4:
            return "fifth-receipt"
        if sixth.get("latestForeignCredit") == 1893:
            return "peer-stamp"
    return "remainder"


def run():
    def admit(policy, words, sixth):
        return choose(words, sixth) == policy

    return rig["run"](GATES, admit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "receipts.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Replayed the three local donor-0 gates on both arms and all sixteen placements.")
