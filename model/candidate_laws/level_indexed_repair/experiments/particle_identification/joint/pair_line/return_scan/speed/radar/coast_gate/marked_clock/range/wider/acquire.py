"""Widen the original optical preparation, preserving the physical buyers and cuts."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
PATH = A["COAST"]


def one(width):
    out = {}
    initial = None
    for arm in ("direct", "mirror"):
        cut, ids, word, prefix = A["prepare"](width, 1, arm)
        names = {int(i): int(u) for u, i in ids.items()}
        if initial is None:
            initial = cut.stock.copy(), cut.hand.copy()
        else:
            assert np.array_equal(initial[0], cut.stock)
            out["different_hands"] = [
                names[int(i)] for i in np.flatnonzero(initial[1][:-1] != cut.hand[:-1])
            ]
        sites = {ids[u] for u in PATH}
        sites.update(
            int(j) for i in list(sites) for j in cut.near[i] if j != cut.a.sink
        )
        charts = {
            names[i]: [
                [names.get(int(v)) for v in cut.near[i]],
                [names.get(int(v)) for v in cut.priority[i]],
                int(cut.hand[i]),
            ]
            for i in sites
        }
        panel = {"blank": A["survey"](cut, ids, None, 0), "192": {}}
        for u in PATH:
            panel["192"][str(u)] = A["survey"](cut, ids, u, 192)
        out[arm] = dict(cut_W=word, prefix=prefix, charts=charts, panel=panel)
        print(width, arm, "signed purchases complete", flush=True)
    opened, ids = A["BASE"]["cut"](width, 1, "mirror")
    out["withheld"] = A["M"]["shot"](opened, ids, "withheld")
    return out


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for width in (10, 12):
        result = one(width)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"width{width}.json.gz"
        if sys.argv[1:] and not path.exists():
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
