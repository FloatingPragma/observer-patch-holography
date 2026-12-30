"""Repeat the ordinary pulse from the two held neighbours of observer 0."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))


def acquire(panels):
    data = {}
    for key, panel in panels.items():
        level, seed = map(int, key.split("/"))
        mesh = A["prepare"](level, seed=seed)
        depths = A["layers"](mesh)
        reserve = np.zeros_like(mesh.stock)
        reserve[list(depths)] = 1
        bank = A["Settlement"](
            replace(mesh, stock=reserve, mask=np.zeros_like(mesh.mask))
        ).advance()
        roster = {int(u): row for u, row in panel["roster"].items()}
        for u, (doors, priority) in roster.items():
            assert list(mesh.near[u]) == doors and list(mesh.priority[u]) == priority
        old = panel["displaced"]
        sources = set(roster[0][0]) - {old}
        assert len(sources) == 2 and all(depths[s] == 1 for s in sources)
        data[key] = {}
        for dose in (24, 96):
            for u, name in ((0, "central"), (old, "displaced")):
                assert A["purchase"](bank, u, dose) == panel["books"][f"{name}/{dose}"]
            for u in sorted(sources):
                pages = A["purchase"](bank, u, dose)
                assert set(map(int, pages)) <= roster.keys()
                data[key].setdefault(str(u), {})[str(dose)] = pages
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    panels = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    content = json.dumps(
        acquire(panels), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "neighbours.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(content, mtime=0))
    assert content == gzip.decompress(path.read_bytes())
    print("24 held releases and both original source controls verified")
