"""Register W with one source home at a time. Require identical local journals."""

from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
SCRIPT = run_path(str(HERE / "acquire.py"))
LAB = SCRIPT["LAB"]
swap = run_path(str(LAW / "experiments/collective_current/two_remaining/nearby.py"))[
    "swap"
]
read = run_path(str(HERE / "read.py"))
DATA = read["load"](HERE / "sealed.json.gz")
OUT = HERE / "reports.json.gz"


def registration(width, peer, W):
    base = LAB["RIG"]["opening"]

    def instrument(*args):
        old, slot, ring = base(*args)
        mesh, idx = swap(old, slot(W), slot(peer))

        def loc(u):
            return int(idx[slot(u)])

        assert loc(W) == 0 and loc(peer) == mesh.bea
        return mesh, loc, ring

    LAB["RIG"]["opening"] = instrument
    try:
        rig = LAB["prepare"](width)
    finally:
        LAB["RIG"]["opening"] = base
    return rig


def collect(width, peer, data=DATA):
    W = data["visitor"]
    rig = registration(width, peer, W)
    loc, mesh, fund = rig["loc"], rig["mesh"], rig["fund"]

    def tickets(old, bank):
        import numpy as np

        a = old.credit + old.debit
        out = {}
        for j in np.flatnonzero(bank.credit + bank.debit > a):
            i = int(j)
            name = str(2 * mesh.names[i // 2] + i % 2)
            out[name] = bank.words(i)[int(a[i]) :].tobytes().hex()
        return out

    from continuation import reserve, advance_reserved

    marks = {}
    panel = read["load"](HERE.parent / "books.json.gz")
    for key, row in panel["cases"].items():
        donors = len(bytes.fromhex(row["formation"].get("2", "")))
        direct = [
            u
            for u, bid in row["source"]
            if len(bid) == 1 and str(u) not in row["formation"]
        ]
        start, formation = rig["source_bank"]([2] * donors + direct)
        assert formation == row["formation"]
        bank = fund(start, [2] * 3)
        assert tickets(start, bank) == row["pulse"]
        assert bank.credit[0] == 0
        frozen = []
        for shot in data["cases"][key]["shots"]:
            nxt = reserve(bank, [0])
            advance_reserved(nxt, [0], limit=0)
            while not nxt.settled:
                before = int(nxt.credit[0])
                nxt.advance(limit=1)
                if nxt.credit[0] > before:
                    assert nxt.credit[0] == before + 1
                    assert nxt.words(0)[-1] % 8 >= 3
                    frozen.append(int(nxt.front[0, before]))
            assert tickets(bank, nxt) == shot["books"]
            bank = nxt
        marks[key] = [
            bank.front[j, : bank.credit[loc(u)]].tolist()
            for j, u in enumerate((W, peer))
        ]
        assert frozen == marks[key][0]
    return marks


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions.")
    table = {str(u): collect(10, u) for u in read["ABC"]}
    assert table == {str(u): collect(14, u) for u in read["ABC"]}
    raw = json.dumps(table, sort_keys=True, separators=(",", ":")).encode()
    if not OUT.exists():
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print("W saw", table["7"]["012"][0], table["7"]["paid"][0])
