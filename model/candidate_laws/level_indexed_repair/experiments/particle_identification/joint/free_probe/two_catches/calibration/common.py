"""Shared six-dose reference histories and seven-dose test preparations."""

from collections import Counter
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parents[1] / "program.py"))
inlets = lab["source"]["r"]["PATH"]
C = lab["C"]
L = lab["L"]


def menus(n):
    return {
        "".join(map(str, indices)): Counter(inlets[i] for i in indices)
        for indices in combinations_with_replacement(range(5), n)
    }


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def compressed(data):
    return gzip.compress(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode(), mtime=0
    )


def gather(n, width):
    parent = run_path(str(HERE.parents[1] / "acquire.py"))
    probes = (*inlets, L) if n == 6 else (L,)

    def inquiry(base, pay):
        ready, launch = pay(base, {C: 1})
        return [launch, {u: pay(ready, {u: 1})[1] for u in probes}]

    studies = parent["base"]["acquire"](width, menus(n), inquiry=inquiry, tail=100)
    return {m: run["rows"] for m, run in studies.items()}


def archive(n, record):
    data = gather(n, 2)
    assert data == gather(n, 3)
    path = HERE / ("six.json.gz" if n == 6 else "seven.json.gz")
    raw = compressed(data)
    if record:
        with path.open("xb") as f:
            f.write(raw)
    assert gzip.decompress(path.read_bytes()) == gzip.decompress(raw)
