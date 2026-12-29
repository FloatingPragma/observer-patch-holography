"""Extend the optical face trials on copies and test all three local doors."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "parity_acquire.py"))
OPT = P["EXP"]["OPT"]
FACE = run_path(str(OPT / "catch_field.py"))
LAB, D, X, B = P["LAB"], P["D"], P["X"], P["B"]
ROW = LAB["load"](OPT / "catch_field.json.gz")["rows"]


def ask(bank, ids, menu):
    return {
        label: P["survey"](bank, ids, held=label == "held", menu=menu)
        for label in ("held", "working")
    }


def take(width):
    controls = {}
    mesh, ids, _ = FACE["DRIVE"]["mount"](width, 1, "blank", "V-first")
    assert mesh.stock[ids[D]] == mesh.stock[ids[B]] == 1 and mesh.stock[ids[X]] == 0
    for doors in product(range(3), repeat=3):
        hand = mesh.hand.copy()
        for u, k in zip((D, X, B), doors, strict=True):
            hand[ids[u]] = k
        bank = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
        assert bank.settled and not LAB["book"](bank)
        controls["".join(map(str, doors))] = ask(bank, ids, ["XD", "XXD"])
    optical = {}
    for key, row in ROW.items():
        sign, case, name = key.split("/")
        target = FACE["L"] if name == "held" else FACE["R"]
        mesh, ids, starts, route = FACE["opening"](width, int(sign), case, target)
        hand = mesh.hand.copy()
        for label, k in row["knobs"].items():
            hand[ids[int(label)]] = k
        bank = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
        funds = [ids[u] for u in starts]
        bank = LAB["reserve"](bank, funds)
        LAB["admit"](bank, funds)
        assert bank.settled
        book = LAB["book"](bank)
        actual = FACE["DRIVE"]["READ"]["path_of"](book, starts[0]) if book else []
        assert actual == route
        raw = FACE["EXP"]["RIG"]["serialize"](book, route)
        assert sha256(bytes.fromhex(raw)).hexdigest() == row["prefixSHA256"]
        assert all(
            FACE["EXP"]["assay"](bank, ids, int(v)) == p
            for v, p in row["caught"].items()
        )
        optical[key] = ask(bank, ids, ["X", "XD"])
    return dict(controls=controls, optical=optical)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    path = HERE / "doors.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars agreed on 27 local door settings and 36 face exposures.")
