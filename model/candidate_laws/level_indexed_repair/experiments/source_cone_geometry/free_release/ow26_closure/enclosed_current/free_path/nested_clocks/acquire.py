"""Run the same pulse and spend one grant at each forecast launch site."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
A = LAB["A"]
P = run_path(str(HERE / "predict.py"))


def acquire():
    mesh = A["prepare"](202, seed=2026)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    bank = A["Settlement"](replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))).advance()
    _, roster, sink, known = P["inputs"]()
    assert mesh.sink == sink
    for u, (near, order) in roster.items():
        assert mesh.near[u].tolist() == near and mesh.priority[u].tolist() == order
    sites = sorted(map(int, LAB["load"](HERE / "predictions.json.gz")))
    result = {}
    for reverse in (False, True):
        start, source = LAB["shot"](bank, 3, 96, reverse=reverse)
        assert source == known
        for u in sites:
            _, pages = LAB["shot"](start, u, 1, reverse=reverse)
            if reverse:
                assert result[str(u)] == pages
            else:
                result[str(u)] = pages
        print(len(result), "settled copies, reverse", reverse, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for initial capture.")
    pages = acquire()
    path = HERE / "flights.json.gz"
    if sys.argv[1:]:
        data = json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
        with path.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert LAB["load"](path) == pages
    print(sha256(path.read_bytes()).hexdigest())
