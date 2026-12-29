"""Run the unchanged five-grant experiment with a two-contact detector."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE.parent / "run.py"))
chart, physical = base["chart"], base["physical"]


def prepare(guide):
    s, u, t, b, w, z, p, r, y, e = guide
    j, = set(chart(w)) & set(chart(s))
    x, = set(chart(j)) - {s, w}
    a = chart(y)[(chart(y).index(b) + 1) % 3]
    c, = set(chart(a)) & set(chart(e))
    k, = set(chart(e)) - {c, w}
    d, = set(chart(k)) & set(chart(x))
    f, = set(chart(d)) - {x, k}
    return a, c, j, x, k, d, f


def exposure(width, priority, guide, arm, roster):
    s, u, t, b, w, z, p, r, y, e = guide
    a, c, j, x, k, d, f = prepare(guide)
    assert len(set(guide) | {a, c, j, x, k, d, f}) == 17
    mesh, ids, _ = base["assemble"](width, priority, False)
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    residents = {s, u, b, w, z, p, r, y, a, c, e, k, d}
    if arm == "vacant":
        residents.remove(d)
    for v in residents:
        stock[ids[v]] = 1
    for v, to in (
        (s, u), (u, s), (t, b), (b, t), (w, b), (z, p), (p, r), (r, y), (y, b),
        (a, c), (c, e), (e, w), (j, x if arm == "divert" else w), (k, d), (d, f),
    ):
        hand[ids[v]] = (chart(v).index(to) + int(v == s)) % 3
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not cold.tape.size
    grants = [u] * 5 if arm == "neutral" else [s] + [u] * 4
    # Some K stations have a collecting door. Read K by bilateral tickets.
    return base["record"](cold, ids, [*guide[:-1], j, d], roster, grants)


def capture(width):
    rosters = [{}, {}]
    cases = {}
    for i, guide in enumerate(base["guides"]()):
        for p, roster in enumerate(rosters):
            for arm in ("full", "vacant", "divert", "neutral"):
                cases[f"{i}/{p}/{arm}"] = exposure(width, p, guide, arm, roster)
    return dict(cases=cases, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create missing books.")
    result = capture(4)
    assert result == capture(7)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "region.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(result["cases"]), "exposures. Both collars reproduce the tickets and price panels.")
