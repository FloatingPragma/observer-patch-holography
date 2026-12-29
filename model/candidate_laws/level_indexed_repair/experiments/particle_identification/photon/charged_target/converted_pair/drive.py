"""Test two separately funded outputs and a common receiving clock after the flight."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
JOINT = run_path(str(HERE / "joint.py"))
EXP, LAB, READ = (JOINT[k] for k in ("EXP", "LAB", "READ"))
A, B, T, D, N, W, U = (EXP[k] for k in ("A", "B", "T", "D", "N", "W", "U"))
Y, Z, V, C, M = 32676982, 32676882, 32676977, 32676887, 32676880
LEFT, RIGHT, END = 32676981, 32674317, 32674313
PANEL = (T, B, D, A, N, Y, Z, V, C, M, LEFT, RIGHT, END)
CASES = ("flight", "last", "miss", "blank")


def mount(width, turn, case, mode):
    mesh, ids, rail, starts = EXP["opening"](width, turn, case)
    h, s, order = mesh.hand.copy(), mesh.stock.copy(), mesh.priority.copy()
    for u in PANEL:
        assert tuple(int(k) for k in order[ids[u]] if k >= 0) == tuple(
            ids[v] for v in READ["inbound"](u)
        )
    vacant = {W, U, Y, Z, M, LEFT, RIGHT, END, 32676879, 32676984}
    if mode == "separate":
        vacant.update([V, C])
    if mode == "no-V":
        vacant.add(V)
    if mode == "no-C":
        vacant.add(C)
    assert not set(rail).intersection(vacant)
    for u in vacant:
        s[ids[u]] = 0
    for u, v in (
        (A, Y),
        (N, D),
        (Y, LEFT if mode == "separate" else V),
        (Z, RIGHT if mode == "separate" else C),
        (V, M),
        (C, M),
        (M, END),
    ):
        h[ids[u]] = LAB["peers"](u).index(v)
    if mode not in ("separate", "C-first"):
        order[ids[M]] = order[ids[M]][::-1].copy()
    return replace(mesh, stock=s, hand=h, priority=order), ids, starts


def prepare(width, turn, case, mode):
    mesh, ids, starts = mount(width, turn, case, mode)
    bank = LAB["SP"]["Settlement"](mesh).advance()
    assert bank.settled and not bank.credit.any() and not mesh.mask.any()
    opening = {u: EXP["assay"](bank, ids, u) for u in PANEL}
    funds = [ids[u] for u in starts]
    bank = LAB["reserve"](bank, funds)
    LAB["admit"](bank, funds)
    before = LAB["book"](bank)
    assert bank.settled and not (set(before) & {A, Y, Z, M, V, C, LEFT, RIGHT, END})
    route = READ["path_of"](before, starts[0]) if starts else []
    prefix = EXP["RIG"]["serialize"](before, route)
    return bank, ids, before, prefix, opening


def drive(bank, ids, before, a, n):
    grants = [ids[A]] * a + [ids[N]] * n
    child = LAB["reserve"](bank, grants)
    LAB["admit"](child, grants, limit=0)
    second = {}
    while not child.settled:
        child.advance(limit=1)
        for u in (Y, Z):
            if u not in second and child.credit[ids[u]] == 2:
                assert not child.debit[ids[u]]
                second[u] = EXP["assay"](child, ids, u)
    return {
        "books": JOINT["words_since"](child, ids, before),
        "on_second": second,
        "final": {u: EXP["assay"](child, ids, u) for u in PANEL},
    }


def take(width):
    data = {"flights": {}, "openings": {}, "trials": {}}
    for turn in (1, -1):
        for case in CASES:
            for mode in ("separate", "V-first", "C-first", "no-V", "no-C"):
                bank, ids, before, prefix, panel = prepare(width, turn, case, mode)
                key = f"{turn}/{case}"
                assert data["flights"].setdefault(key, prefix) == prefix
                assert data["openings"].setdefault(mode, panel) == panel
                doses = (
                    ((0, 0), (4, 0), (0, 5), (4, 5), (3, 5))
                    if mode == "separate"
                    else ((3, 5),)
                )
                for a, n in doses:
                    data["trials"][f"{key}/{mode}/{a}/{n}"] = drive(
                        bank, ids, before, a, n
                    )
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "drive.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data["trials"]), "funding and receiver tests agreed on both collars.")
