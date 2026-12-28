"""Acquire separate scientific notebooks and disposable paid task challenges."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parents[1] / "charge/transfer/second/run.py"))
chart, physical = prior["chart"], prior["physical"]
DOSES = {
    "sham": (0, 0),
    "both": (3, 3),
    "no-X": (3, 0),
    "no-S": (0, 3),
    "less-S": (2, 3),
}


def run(width):
    groups = list(prior["guides"]())
    rosters = [{}, {}]
    cases = {}
    for i, g in enumerate(groups):
        s, u, t, b, w, z, p, r, y, end = g
        (x,) = set(chart(u)) - {s, t}
        sites = sorted(
            set(g)
            | set(chart(s))
            | set(chart(u))
            | set(chart(x))
            | {chart(v)[0] for v in chart(s)}
        )
        for order, roster in enumerate(rosters):
            mesh, ids, _ = prior["assemble"](width, order, False)
            hand = np.zeros_like(mesh.hand)
            for v, d in [
                (s, u),
                (u, s),
                (t, b),
                (b, t),
                (w, end),
                (z, p),
                (p, r),
                (r, y),
                (y, b),
                (x, u),
            ]:
                hand[ids[v]] = (chart(v).index(d) + int(v == s) - int(v == x)) % 3
            for rest in (0, 1):
                stock = np.zeros_like(mesh.stock)
                for v in (u, b, w, z, p, r, y):
                    stock[ids[v]] = 1
                stock[ids[s]] = rest
                cold = physical.Settlement(
                    replace(mesh, stock=stock, hand=hand)
                ).advance()
                for case, (a, d) in DOSES.items():
                    if i and case not in ("sham", "both"):
                        continue
                    cases[f"{i}/{order}/{rest}/{case}"] = prior["record"](
                        cold, ids, sites, roster, [s] * a + [x] * d
                    )
    return dict(guides=groups, rosters=rosters, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(data["cases"]), "native exposures with bilateral challenges, both collars."
    )
