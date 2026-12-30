"""Hold the entering W transfer fixed and take two other paid exits at N."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "intact.py"))
SITE = LAB["SITE"]
ORIGINAL = run_path(str(HERE.parent / "read.py"))["OLD"]


def campaign(label, previous):
    width, sense = map(int, label.split("/"))
    out = {}
    for stop in "WZ":
        route, (entry,) = LAB["RIG"]["FORK"]["catch"](
            width, sense, SITE[stop], True, stop_numbers=(6,)
        )
        assert json.loads(json.dumps(route)) == previous[label + "/" + stop]["flight"]
        out[stop] = {
            "intact": LAB["clear"](entry, SITE["W"], False),
            "withdrawn": LAB["clear"](entry, SITE["W"], True),
        }
    return out


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    previous = json.loads(gzip.decompress(ORIGINAL.read_bytes()))
    results = {k: campaign(k, previous) for k in ("5/1", "6/-1")}
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "fork.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    main()
