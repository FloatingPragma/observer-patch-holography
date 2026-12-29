"""Hold out a third input from the last-payer replacement, then close on V."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE / "drive.py"))
LAB, READ, EXP = (DRIVE[k] for k in ("LAB", "READ", "EXP"))
A, N, M, V, RIGHT, END = (DRIVE[k] for k in ("A", "N", "M", "V", "RIGHT", "END"))
LINK = 32674318
REPORT = (RIGHT, LINK, END, M, V)
SOURCES = (*DRIVE["CASES"], *LAB["guide"][-6:-1])


def prepare(width, turn, case, mode, gap):
    mesh, ids, starts = DRIVE["mount"](width, turn, case, mode)
    if isinstance(case, int):
        starts = [case]
    s, h = mesh.stock.copy(), mesh.hand.copy()
    s[ids[RIGHT]] = 1
    s[ids[LINK]] = int(not gap)
    for u, v in ((RIGHT, LINK), (LINK, END), (END, M)):
        h[ids[u]] = LAB["peers"](u).index(v)
        assert tuple(int(k) for k in mesh.priority[ids[u]] if k >= 0) == tuple(
            ids[w] for w in READ["inbound"](u)
        )
    bank = LAB["SP"]["Settlement"](replace(mesh, stock=s, hand=h)).advance()
    assert bank.settled and not bank.credit.any()
    doses = [[ids[u] for u in starts], [ids[A]] * 3 + [ids[N]] * 5, [ids[V]] * 3]
    bank = LAB["reserve"](bank, sum(doses, []))
    LAB["admit"](bank, doses[0])
    before = LAB["book"](bank)
    assert bank.settled and not set(before).intersection(REPORT)
    route = READ["path_of"](before, starts[0]) if starts else []
    prefix = EXP["RIG"]["serialize"](before, route)
    return bank, ids, doses, before, prefix


def take(width):
    data = {"flights": {}, "panels": {}, "trials": {}}
    for turn in (1, -1):
        for case in SOURCES:
            key = f"{turn}/{case}"
            for mode, gap in (
                ("V-first", False),
                ("V-first", True),
                ("C-first", False),
            ):
                bank, ids, doses, before, prefix = prepare(width, turn, case, mode, gap)
                assert data["flights"].setdefault(key, prefix) == prefix
                setting = f"{mode}/{int(gap)}"
                if setting not in data["panels"]:
                    data["panels"][setting] = {
                        u: EXP["assay"](bank, ids, u) for u in REPORT
                    }
                LAB["admit"](bank, doses[1])
                assert bank.settled
                books = DRIVE["JOINT"]["words_since"](bank, ids, before)
                at_rest = LAB["book"](bank)
                prior = int(bank.debit[ids[V]])
                LAB["admit"](bank, doses[2], limit=0)
                while int(bank.debit[ids[V]]) == prior:
                    bank.advance(limit=1)
                    assert not bank.settled
                close = DRIVE["JOINT"]["words_since"](bank, ids, at_rest)
                assert len(close[V]) == 6
                data["trials"][f"{key}/{setting}"] = [books, close]
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "third.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data["trials"]), "third-receipt comparisons matched on both collars.")
