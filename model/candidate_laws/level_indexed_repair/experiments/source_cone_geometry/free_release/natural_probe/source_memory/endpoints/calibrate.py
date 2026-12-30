"""Harmonic scores from the independently measured working door mesh."""

import gzip
import json
from math import lcm
from pathlib import Path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent


def fit(chart, sink):
    homes = sorted(chart)
    position = {h: i for i, h in enumerate(homes)}
    exits = [(u, k) for u in homes for k, v in enumerate(chart[u][0]) if v == sink]
    a = fmpz_mat(len(homes), len(homes))
    b = fmpz_mat(len(homes), len(exits))
    for i, h in enumerate(homes):
        a[i, i] = 3
        for k, v in enumerate(chart[h][0]):
            if v == sink:
                b[i, exits.index((h, k))] += 1
            else:
                a[i, position[v]] -= 1
    solutions = a.solve(b)
    scales = [
        lcm(*(int(solutions[i, k].denominator) for i in range(len(homes))))
        for k in range(len(exits))
    ]
    coefficients = [
        [int(solutions[i, k] * scales[k]) for k in range(len(exits))]
        for i in range(len(homes))
    ]
    return dict(scales=scales, exits=exits, coefficients=coefficients)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    panels = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    scores = {
        k: fit({int(h): r for h, r in p["chart"].items()}, p["sink"])
        for k, p in panels.items()
    }
    raw = json.dumps(scores, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "scores.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
