"""Activate a third payer to test the two original observers' clock rates."""

from pathlib import Path
from runpy import run_path
import json
import gzip
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "acquire.py"))
N, W, P, Z = RIG["CAL"]["CREW"]


def campaign(name):
    w, sense = map(int, name.split("/"))
    _, (cut,) = RIG["RIG"]["FORK"]["catch"](w, sense, P, True, stop_numbers=(7,))
    base, prep = RIG["RIG"]["commissioned"](cut, N)
    rows = {}
    for label, source, count in (("N", N, 6), ("W", W, 18), ("P", P, 18), ("Z", Z, 18)):
        lab = RIG["copy"](base)
        rows[label] = [RIG["EXPOSE"](lab, funds=[source]) for _ in range(2 * count)]
    return dict(preparation=prep, rows=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(
        {k: campaign(k) for k in ("5/1", "6/-1")}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "payers.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
