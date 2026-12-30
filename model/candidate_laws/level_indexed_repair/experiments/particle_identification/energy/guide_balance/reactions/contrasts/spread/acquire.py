"""Apply two distinct passive three-gate encodings to the existing donor releases."""

from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
native = run_path(str(HERE.parents[1] / "relay_native.py"))
ENCODINGS = {"nested": (1, 3, 7), "separated": (3, 12, 16)}


def acquire(pentad):
    encodings = (
        {",".join(map(str, group)): group for group in combinations((1, 2, 3, 5, 7), 3)}
        if pentad
        else ENCODINGS
    )

    guides = json.loads(
        gzip.decompress((HERE.parents[2] / "books.json.gz").read_bytes())
    )
    cases = {}
    for name, guide in guides.items():
        cases[name] = {}
        rows = guide["cases"]
        if pentad:
            pair, order = ("0,2", "ji") if name == "long" else ("0,4", "ij")
            selected = [(pair, "joint"), (pair, "ij"), ("2,4", "joint"), ("2,4", order)]
            keys = [f"{i}/00/{schedule}" for i, schedule in selected]
            rows = {k: guide["cases"][k] for k in keys}
        for label, marks in encodings.items():
            bank, ids = native["opening"](guide, marks)
            cases[name][label] = {
                k: native["capture"](bank, ids, guide["receiver"], row["funding"])
                for k, row in rows.items()
            }
    return {"gateBits": encodings, "cases": cases}


if __name__ == "__main__":
    options = sorted(sys.argv[1:])
    if not __debug__ or options not in (
        [],
        ["--pentad"],
        ["--record"],
        ["--pentad", "--record"],
    ):
        raise SystemExit(
            "Enable assertions. --record creates a missing archive, optionally --pentad."
        )
    for pentad in (False, True) if not options else ("--pentad" in options,):
        data = acquire(pentad)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / ("pentad.json.gz" if pentad else "books.json.gz")
        if "--record" in options:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(
            sum(len(rows) for arms in data["cases"].values() for rows in arms.values()),
            "capture records agree.",
        )
