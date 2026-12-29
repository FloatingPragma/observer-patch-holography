"""Address four finite donor histories with a paid disjoint gate for each one."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "acquire.py"))
NEW = ("issue/1", "issue/2", "receipt/1", "receipt/2")


def split(words):
    gate = parent["classify"](words)
    if gate != "eleven-other":
        return gate
    second, fifth = words[1] & 7, words[4] & 7
    assert second in (2, 5) and fifth in (4, 5)
    return ("issue" if second == 2 else "receipt") + "/" + str(fifth - 3)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = parent["run"](NEW, split)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "receipts.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified all 128 finer local-gate trials.")
