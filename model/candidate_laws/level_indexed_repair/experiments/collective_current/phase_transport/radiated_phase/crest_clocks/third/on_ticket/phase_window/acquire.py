"""Bid at both neighbours on copies of the unaltered short prompt train."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "acquire.py"))


def survey(bank, ix, roster, reverse, wait):
    from continuation import reserve, advance_reserved

    bids = {}
    for u in (None, 62737, 62742, 62832):
        g = {ix[u]: 96} if u else {}
        copy = reserve(bank, g)
        advance_reserved(copy, g, reverse=bool(reverse))
        assert copy.settled and not copy.remaining
        bids[f"{u}/96" if u else "zero"] = {
            v: copy.words(ix[v]).tobytes().hex() for v in roster
        }
    return bids


def acquire():
    old = json.loads(gzip.decompress((HERE.parent / "survey.json.gz").read_bytes()))
    data = {}
    for rev in (0, 1):
        for wait in ("plain", "prompt"):
            key = f"{rev}/2/three/{wait}"
            row = T["native_trial"](
                ("three", 2, 1, 52, rev, "last", "three"),
                wait,
                survey=survey,
                blind=True,
            )
            bids = row.pop("cuts")
            data[key] = {k: v for k, v in bids.items() if k != "zero"}
            row["cuts"] = {"zero": bids["zero"]}
            assert json.loads(json.dumps(row)) == old[key]
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "purchases.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Two windows, priced after both answers, with and without marks.")
