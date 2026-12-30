"""Measure the other 27 prepared starts after finding a transient in the W blank."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
RIG, S = LAB["RIG"], LAB["S"]


def campaign(label):
    width, sense = map(int, label.split("/"))
    _, (cut,) = RIG["FORK"]["catch"](width, sense, LAB["P"], True, stop_numbers=(7,))
    base, _ = RIG["commissioned"](cut, LAB["N"])
    rows = {}
    for k in sorted(set(S["ALL"]) - S["reachable"]()):
        lab = LAB["copy"](base)
        turns = [
            v for v, n in zip(LAB["CAL"]["CREW"], k, strict=True) for _ in range(n)
        ]
        setup = LAB["EXPOSE"](lab, turns=turns)
        rows["".join(map(str, k))] = dict(setup=setup, drive=LAB["drive"](lab))
    assert len(rows) == 27
    return rows


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    payload = json.dumps(
        {k: campaign(k) for k in ("5/1", "6/-1")}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "transient.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload


if __name__ == "__main__":
    main()
