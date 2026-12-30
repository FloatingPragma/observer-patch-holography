"""Reserve the actual sixth (W) and seventh (N) payments before P or Y receives."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "native.py"))
LAB, OLD = A["LAB"], A["OLD"]
W, N, P = (A[u] for u in ("W", "N", "P"))


def run(width, sense):
    x = LAB["A"]["X"]
    original, ids, _ = OLD["TRAP"]["mounted"](width, sense, "flight", x)
    lab = OLD["Lab"](OLD["clone"](original, ids), ids)
    guide = OLD["GUIDE"]
    for u, v in zip(guide, (*guide[1:], OLD["END"])):
        lab.face(u, v, [])
    lab.funds(x, 1)
    bank = lab.b
    bank.progress[1] = 0
    result = {"flight": [], "trials": {}}
    for _ in range(45):
        before = bank.debit.copy()
        status = lab.engine.advance(
            ctypes.byref(lab.view), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
        )
        assert status == 0
        for i in np.flatnonzero(bank.debit != before):
            ticket = lab.ticket(lab.names[int(i)])
            result["flight"].append(ticket)
            if ticket[0] == x:
                lab.park(x)
            at = ticket[1]
            if at in (W, N):
                for name, gift in (("blank", None), ("catch", "catch")):
                    row = A["survey"](lab, at, gift)
                    row.pop("graph")
                    result["trials"][("W" if at == W else "N") + "/" + name] = row
            if at == N:
                assert [t[1] for t in result["flight"]][-2:] == [W, N]
                print(
                    width,
                    sense,
                    len(result["flight"]),
                    "original flight payments",
                    flush=True,
                )
                return result
    raise AssertionError("N did not receive the source")


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {f"{w}/{s}": run(w, s) for w, s in ((5, 1), (6, -1))}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "early.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
