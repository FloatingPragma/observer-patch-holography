"""Operate two opaque shutters, two terminal counters and four paid closing clocks."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "loss/acquire.py"))
BENCH = runpy.run_path(str(HERE.parent / "angular_aperture/work/acquire.py"))
peers, words = LAB["peers"], LAB["words"]
SECTORS = (2, 4)
SHUTTERS = (2011, 2019)
OUTPUTS = (167, 1601)
MARKERS = {2014: 2011, 2022: 2019, 162: 167, 1606: 1601}


def exposure(width, sector, sense, mask, port, funded):
    mesh, loc, stock, hand = BENCH["base"](width, sector, sense)
    for u in BENCH["SHUTTERS"]:
        stock[loc(u)] = 1
    for i, (u, reserve_site) in enumerate(zip(SHUTTERS, (185, 189))):
        live = (mask >> i) & 1
        stock[loc(u)] = live
        stock[loc(reserve_site)] = 1 - live
    stock[loc(160)] = 1
    for u in OUTPUTS:
        stock[loc(u)] = 0
    hand[loc(160)] = peers(160).index(OUTPUTS[port])
    for marker, receiver in MARKERS.items():
        hand[loc(marker)] = peers(marker).index(receiver)
    cold = LAB["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not words(cold) and not cold.mask.any()
    grant = {loc(1940): 1} if funded else {}
    bank = LAB["reserve"](cold, grant)
    LAB["advance_reserved"](bank, grant)
    assert bank.settled and not bank.stock[mesh.sink]
    science = words(bank)
    marker_units = {loc(u): 1 for u in MARKERS}
    closed = LAB["reserve"](bank, marker_units)
    LAB["advance_reserved"](closed, marker_units, limit=0)
    for u in MARKERS:
        assert not bank.debit[loc(u)] and not bank.credit[loc(u)]
        assert LAB["attempt"](closed, loc(u))
    return {"science": science, "closed": words(closed)}


def acquire(width):
    cases, rosters = {}, {}
    for sector, sense, mask, port in product(SECTORS, (-1, 1), range(4), (0, 1)):
        key = f"{sector}/{sense}/{mask}/{port}"
        cases[key] = exposure(width, sector, sense, mask, port, True)
    for mask, port in product(range(4), (0, 1)):
        cases[f"dark/{mask}/{port}"] = exposure(width, 2, 1, mask, port, False)
    for row in cases.values():
        for u in row["closed"]:
            rosters[u] = peers(int(u))
    return dict(cases=cases, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("32 one-grant exposures and eight blanks reproduced on both Level 202 collars.")
