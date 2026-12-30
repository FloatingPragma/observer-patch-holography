"""Reacquire the missing short-gap causal panel at the radius-52 work mounting."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
THREE = HERE.parents[1]
causal = run_path(str(THREE / "acquire.py"))["causal"]


def acquire():
    previous = json.loads(gzip.decompress((THREE / "clocks.json.gz").read_bytes()))
    scans = {}
    for rev in (False, True):
        for arm in ("blank", "three"):
            chart, panel = causal(1, 2, rev, arm, 52)
            assert {str(k): v for k, v in chart.items()} == previous["chart"]
            scans[f"{int(rev)}/{arm}"] = panel
    return scans


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "short.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Short-gap train and blank match on both enrolled outer windows.")
