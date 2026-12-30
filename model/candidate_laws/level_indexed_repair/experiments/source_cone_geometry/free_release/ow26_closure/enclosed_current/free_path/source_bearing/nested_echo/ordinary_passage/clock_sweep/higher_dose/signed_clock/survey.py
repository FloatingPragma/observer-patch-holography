"""Purchase the opening inventory test at the one new home reached by held signals."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def extension():
    bids = json.loads(gzip.decompress((HERE / "opening-bids.json.gz").read_bytes()))
    assert bids.keys() == {"388"}
    # On a cleared opening a one-unit admission makes a payment exactly when a
    # resident is present. A two-unit admission at the empty home pays one door.
    one, two = bids["388"]
    assert not one and sum(op < 3 for op in bytes.fromhex(two["388"])) == 1
    return {388: 0}


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record stores new bid books.")
    lab = run_path(str(HERE.parents[2] / "acquire.py"))["LAB"]
    opening = lab["opening"]()
    bids = {"388": []}
    for amount in (1, 2):
        bank = lab["A"]["reserve"](opening, {388: amount})
        cut = bank.debit + bank.credit
        lab["A"]["advance_reserved"](bank, {388: amount})
        forward = lab["PAY"]["words"](bank, cut)
        reverse = lab["A"]["reserve"](opening, {388: amount})
        lab["A"]["advance_reserved"](reverse, {388: amount}, reverse=True)
        assert reverse.settled and bank.settled and forward == lab["PAY"]["words"](reverse, cut)
        bids["388"].append(forward)
    raw = json.dumps(bids, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "opening-bids.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Opening survey extension", extension())


if __name__ == "__main__":
    main()
