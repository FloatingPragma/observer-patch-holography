"""Only fund the four-unit analyzer after observer 12 sees a qualifying source receipt."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from calibration import (
    Settlement,
    advance_reserved,
    arm,
    prepare,
    release,
    reserve,
)  # noqa: E402
from readout import SETTINGS, DONORS  # noqa: E402


def first_in(row):
    return next(
        (
            row["priority"][(word & 7) - 3]
            for word in bytes.fromhex(row["words"])
            if (word & 7) >= 3
        ),
        None,
    )


def collect():
    root = Settlement(prepare(202, seed=1478)).advance()
    raw = {"cold": root.fingerprint(), "runs": {}}
    for donor in DONORS:
        offered = release(root, donor)
        prior = arm(root, offered, [0, 12])
        # The controller reads only 12's first post-enrolment receipt.
        accept = first_in(prior["12"]) in (25, 27)
        runs = {}
        for first, last in SETTINGS:
            bank = offered
            row = {"query": None}
            if accept:
                pre = release(bank, first)
                bank = reserve(pre, [last] * 3)
                advance_reserved(bank, [last] * 3)
                row["query"] = {
                    "first": arm(offered, pre, [0]),
                    "last": arm(pre, bank, [0]),
                }
            # A full turn by 5 gives 12 a positive close, including a silent preparation.
            closed = reserve(bank, [5] * 4)
            advance_reserved(closed, [5] * 4, limit=0)
            while closed.credit[12] == bank.credit[12]:
                assert not closed.settled
                advance_reserved(closed, limit=1)
            row["close"] = arm(bank, closed, [12])
            assert first_in(row["close"]["12"]) == 5
            runs[f"{first}+3@{last}"] = row
        raw["runs"][str(donor)] = {"source": prior, "settings": runs}
    return raw


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    content = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(content, mtime=0))
    assert gzip.decompress(path.read_bytes()) == content
    print("Eight gated source/query arms and their closing payments reproduced.")
