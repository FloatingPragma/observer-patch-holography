"""Measure pooled and staged admissions at the same settled openings."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
base = run_path(str(HERE.parents[3] / "acquire.py"))
region = p["p"]["panel"]


def acquire(width):
    def test(after, pay):
        end, paid = pay(after, p["common"])
        _, fresh = pay(end, dict.fromkeys(region, 2), limit=2)
        _, single = pay(end, {p["p"]["prior"]["r"]["past"]["X"]: 1})
        return [paid, fresh, single]

    return {
        mode: d["rows"]
        for mode, d in base["acquire"](width, p["programs"], region, tail=100).items()
    } | {
        mode + "/staged": d["rows"]
        for mode, d in base["acquire"](
            width, p["early"], inquiry=test, tail=100
        ).items()
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    d = acquire(2)
    assert d == acquire(3)
    raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Pooled and staged trials agree at both widths.")
