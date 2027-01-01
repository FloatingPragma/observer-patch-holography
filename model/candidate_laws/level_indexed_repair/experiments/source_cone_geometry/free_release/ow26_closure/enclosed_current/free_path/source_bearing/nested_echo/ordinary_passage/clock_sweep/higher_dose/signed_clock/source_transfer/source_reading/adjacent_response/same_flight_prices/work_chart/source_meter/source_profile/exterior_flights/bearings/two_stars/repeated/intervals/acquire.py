"""Rebuild the two-emitter apparatus. Buy a comparison after the first shot."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
A, E, F, P = (LAB[k] for k in "AEFP")


def sources():
    archived = P["load"](HERE.parents[1] / "books.json.gz")
    panel = F["calibration"]()[0]["panels"]["97"]
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False, True):
        start, word = E["shot"](quiet, 5, 97, reverse=reverse)
        assert word == panel["source"]
        grown = E["weak"](start, panel["trials"][F["WEAK"]], reverse)
        opened, _ = E["shot"](grown, 0, 1, reverse=reverse)
        for case in P["DESIGN"]["CASES"]:
            label = P["DESIGN"]["FLIGHTS"]["label"](case)
            funds = {u: n for u, n in zip((5, 12, 25, 35, 27), case, strict=True) if n}
            source, _, _ = E["spend"](opened, funds, reverse)
            pair = archived["pairs"][label]["7/20"]
            assert LAB["pair"](source, (7, 20), reverse) == pair
            yield mesh, reverse, label, source, pair


def openings():
    for mesh, reverse, label, source, pair in sources():
        base = A["reserve"](source, {7: 1})
        cut = base.credit+base.debit
        A["advance_reserved"](base, {7: 1}, reverse=reverse)
        assert base.settled and P["suffix"](base, cut) == pair["shots"][0]["books"]
        assert base.credit[18] == pair["shots"][0]["credit18"]
        yield mesh, reverse, label, base


def capture():
    pairs = {v: {"panels": {}, "roster": {}} for v in (False, True)}
    for mesh, reverse, label, base in openings():
        pairs[reverse]["sink"] = int(mesh.sink)
        results, roster = pairs[reverse]["panels"], pairs[reverse]["roster"]
        payers = {int(u) for i in (7, 29, 33) for u in mesh.priority[i]}
        assert {0, 16, 18} <= payers and all(u >= 0 and u % 2 == 0 for u in payers)
        cut = base.credit+base.debit
        results[label] = {}
        for control in (False, True):
            grants = {u: 5 if u in (0, 18) else 3 for u in payers}
            if control:
                grants[16] -= 1
                grants[0] += 1
            b = A["reserve"](base, grants)
            A["advance_reserved"](b, grants, reverse=reverse)
            assert b.settled and not b.remaining
            words = P["suffix"](b, cut)
            for k in words:
                u = int(k)
                assert b.stock[u] == 1 and base.stock[u] in (0, 1)
                roster[k] = [mesh.near[u].tolist(), mesh.priority[u].tolist()]
            results[label]["control" if control else "trial"] = dict(
                grants={str(u): v for u, v in grants.items()},
                opening={k: [int(base.stock[int(k)]), int(base.hand[int(k)])] for k in words},
                words=words, loss=int(b.stock[mesh.sink]-base.stock[mesh.sink]))
    assert pairs[False] == pairs[True]
    data = pairs[False]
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
