"""Replay the whole unfunded clearance and assay the terminal on fresh copies."""

from pathlib import Path
from runpy import run_path
import gzip
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
SITES, X, R, L, D, PROBE, LAB, BASE = (
    A[k] for k in ("SITES", "X", "R", "L", "D", "PROBE", "LAB", "BASE")
)
path = run_path(str(PROBE / "clock_hold.py"))["path"]


def one(width, sense, dest):
    ids, opens = A["prepare"](width, sense, dest)
    endpoints = {}
    trails = {}
    for name, b in opens.items():
        probe = BASE["grant"](b, ids, [R])
        BASE["one"](probe, ids, R, X)
        if name != "vacant":
            BASE["one"](probe, ids, X, dest)
        parked = LAB["reserve"](probe, [])
        parked.advance()
        assert parked.settled
        route = path(probe, parked, ids, dest) if name != "vacant" else []
        if name == "vacant":
            assert BASE["archive_delta"](probe, parked, ids) == {}
        loss = int(parked.stock[parked.a.sink]) - int(probe.stock[probe.a.sink])
        trails[name] = dict(
            words=BASE["archive_delta"](probe, parked, ids), route=route, loss=loss
        )
        endpoints[name] = parked
    visited = trails["optical"]["route"]
    assert visited == trails["direct"]["route"] and visited
    active = list(SITES)
    if not trails["optical"]["loss"] and visited[-1] not in active:
        active.append(visited[-1])
    for name, b in endpoints.items():
        trails[name]["end"] = {u: A["test"](b, ids, u) for u in active}
    return trails


def run(width):
    return {
        f"{sense}/{dest}": one(width, sense, dest)
        for sense in (-1, 1)
        for dest in (R, L, D)
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    assert (
        hashlib.sha256((HERE / "CLEARANCE.md").read_bytes()).hexdigest()
        == "e4e46cb43528479e8d220e5fbd89833faa3c4b4df484604771fbe5fbfe5bac14"
    )
    rows = run(3)
    assert rows == run(4)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "clearance.json.gz"
    if sys.argv[1:]:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    for k, v in rows.items():
        t = v["optical"]
        print(k, len(t["route"]) - 1, t["route"][-1], t["loss"])
