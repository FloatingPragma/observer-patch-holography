"""Carry opposite signed work differences to a common hub and read its grounded star."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PHASE = run_path(str(HERE / "phase.py"))
DRIVE, LAB, EXP, JOINT, U, M, Z, P, N = (
    PHASE[k] for k in ("DRIVE", "LAB", "EXP", "JOINT", "C", "M", "Z", "P", "N")
)
S, B = DRIVE["T"], DRIVE["B"]
LEAVES = (S, M, Z)
STAR = (U, *LEAVES)


def readout(cut, ids):
    return PHASE["readout"](cut, ids, path=STAR, pattern=(Z,), warm=18, period=18)


def relay(width, rotation, change):
    mesh, ids, _ = DRIVE["mount"](width, 1, "blank", "V-first")
    stock = mesh.stock.copy()
    stock.fill(0)
    hand = mesh.hand.copy()
    hand.fill(0)
    for u in LEAVES:
        stock[ids[u]] = 1
        hand[ids[u]] = LAB["peers"](u).index(U)
    first, second = LEAVES[rotation], LEAVES[(rotation + 1) % 3]
    hand[ids[U]] = LAB["peers"](U).index(first)
    opening = LAB["SP"]["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert opening.settled and not LAB["book"](opening)
    donors = {1: [first, second], 0: [second, P], -1: [P, P]}[change]
    funding = [ids[u] for u in (U, U, *donors)]
    bank = LAB["reserve"](opening, funding)
    LAB["admit"](bank, funding, limit=0)
    row = {"relay": [], "payout": [], "prices": {}}

    def measure(name):
        row[name] = readout(bank, ids)
        row["prices"][name] = {u: EXP["assay"](bank, ids, u) for u in (*STAR, P)}

    def pay(u, key):
        receipt = LAB["paid"](bank, ids, u)
        if receipt is None:
            return None
        v = LAB["peers"](u)[receipt[0]]
        row[key].append([u, v, *receipt])
        return v

    measure("opening")
    for u in (first, second):
        v = pay(u, "relay")
        if v is None:
            assert pay(U, "relay") == u
            v = pay(u, "relay")
        assert v == U
    assert bank.credit[ids[U]] == 2
    measure("capture")
    while pay(U, "payout") is not None:
        pass
    measure("returned")
    return row


def optical(width, turn, case):
    mesh, ids, starts = DRIVE["mount"](width, turn, case, "V-first")
    cold = LAB["SP"]["Settlement"](mesh).advance()
    assert cold.settled and not LAB["book"](cold)
    funds = [ids[u] for u in starts]
    pump = [ids[N]] * 5
    bank = LAB["reserve"](cold, funds + pump)
    row = {"base": readout(cold, ids), "pump": {}}
    LAB["admit"](bank, funds)
    before = LAB["book"](bank)
    route = DRIVE["READ"]["path_of"](before, starts[0]) if starts else []
    row["books"] = EXP["RIG"]["serialize"](before, route)
    row["paid"] = readout(bank, ids)
    LAB["admit"](bank, pump, limit=0)
    while "two" not in row:
        assert not bank.settled
        bank.advance(limit=1)
        n = int(bank.credit[ids[Z]])
        if n in (1, 2):
            tag = ("one", "two")[n - 1]
            if tag not in row:
                assert not bank.debit[ids[Z]]
                row[tag] = readout(bank, ids)
                row["pump"][tag] = JOINT["words_since"](bank, ids, before)
    return row


def take(width):
    return {
        "relay": {f"{r}/{j}": relay(width, r, j) for r in range(3) for j in (1, 0, -1)},
        "optical": {
            f"{t}/{c}": optical(width, t, c)
            for t in (1, -1)
            for c in ("flight", "blank", "last")
        },
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "star.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Three rotated sign-pair relays and two optical senses matched on both collars."
    )
