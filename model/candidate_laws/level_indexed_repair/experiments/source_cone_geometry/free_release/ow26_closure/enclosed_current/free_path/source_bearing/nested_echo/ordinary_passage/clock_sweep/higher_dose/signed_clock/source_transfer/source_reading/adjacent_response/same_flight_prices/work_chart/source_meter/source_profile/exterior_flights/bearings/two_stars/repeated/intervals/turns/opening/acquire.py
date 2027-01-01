"""Settle copies before the 97-unit source preparation. Leave the hands unchanged."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "acquire.py"))
A = SOURCE["A"]


def capture():
    mesh = A["prepare"](202, seed=1477)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    base = A["Settlement"](replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))).advance()
    group = {1, 2} | {int(v) for u in (1, 2) for v in mesh.near[u]}
    assert all(stock[u] in (0, 1) for u in group)
    data = {"roster": {}, "sink": int(mesh.sink)}
    for tag, payers in (("trial", group), ("control", {1, 2})):
        grants = dict.fromkeys(payers, 7)
        for reverse in (False, True):
            bank = A["reserve"](base, grants)
            A["advance_reserved"](bank, grants, reverse=reverse)
            assert bank.settled and not bank.remaining
            words = SOURCE["P"]["suffix"](bank, base.credit+base.debit)
            opening = {}
            for name in words:
                u = int(name)
                data["roster"][name] = [mesh.near[u].tolist(), mesh.priority[u].tolist()]
                opening[name] = [int(base.stock[u]), int(base.hand[u])]
            panel = {"words": words, "opening": opening, "payers": sorted(payers),
                     "loss": int(bank.stock[mesh.sink]-base.stock[mesh.sink])}
            assert data.setdefault(tag, panel) == panel
            print(tag, reverse, [list(bytes.fromhex(words[k])[:12]) for k in ("1", "2")])
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
