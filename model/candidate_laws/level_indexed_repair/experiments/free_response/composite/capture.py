"""Measure both signs on one cold opening and check the same two exits locally."""

from dataclasses import replace
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
design = runpy.run_path(str(HERE / "aperture.py"))
native = runpy.run_path(str(HERE / "collect.py"))
whole, measure, record = (native[k] for k in ("whole", "measure", "record"))


def run(width):
    rosters = [{}, {}]
    data = {}
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = native["assemble"](width, priority, False)
        for key, names, edges in design["mounts"]():
            stock = np.zeros_like(mesh.stock)
            hand = np.zeros_like(mesh.hand)
            for u, v in edges.items():
                stock[ids[u]] = 1
                hand[ids[u]] = whole.chart(u).index(v)
            cold = whole.Settlement(replace(mesh, stock=stock, hand=hand,
                                            mask=np.zeros_like(mesh.mask), sources=[])).advance()
            assert not cold.tape.size
            d = names[design["D"]]
            row = {label: record(cold, ids, edges, roster, [names[i] for i in design[label]])
                   for label in ("SPLIT", "DOUBLE")}
            row["local"] = [measure(cold, ids, [d] * n, roster)[1] for n in (2, 3)]
            row["slate"] = [
                measure(cold, ids, [names[i] for i in pair], roster)[1]
                for pair in combinations_with_replacement(design["SOURCES"], 2)
            ]
            data[f"{key}/{priority}"] = row
    return dict(rosters=rosters, data=data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    path = HERE / "aperture.json.gz"
    data = run(4)
    assert len(data["data"]) == 24 and data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("24 panels and both launch controls verified at both widths")
