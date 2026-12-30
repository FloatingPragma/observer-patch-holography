"""Measure the opening with separate, single-parity purchases."""

import gzip
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "common.py"))
lab = p["lab"]


def sites():
    area = set(p["inlets"])
    for _ in range(10):
        area |= {v for u in area for v in lab["chart"](u)}
    return sorted(u for u in area if lab["working"](u))


def acquire(width):
    parent = run_path(str(HERE.parents[1] / "acquire.py"))

    def inquiry(base, pay):
        return [
            pay(base, dict.fromkeys((u for u in sites() if u % 2 == side), 2), limit=2)[
                1
            ]
            for side in range(2)
        ]

    study = parent["base"]["acquire"](width, {"blank": {}}, inquiry=inquiry, tail=100)
    return {m: r["rows"]["blank"][1] for m, r in study.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(2)
    assert data == acquire(3)
    raw = p["compressed"](data)
    path = HERE / "survey.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(raw)
    assert gzip.decompress(path.read_bytes()) == gzip.decompress(raw)
    print(len(sites()), "opening workers surveyed")
