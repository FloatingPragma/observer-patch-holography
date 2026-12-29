"""Compare two neutral preparations on one opening, including the delivered date."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "joint.py"))
EXP, LAB = RIG["EXP"], RIG["LAB"]
T, D, N, W, J, X, B = (RIG[k] for k in ("T", "D", "N", "W", "J", "X", "B"))
Z = 32676882
PANEL = (T, D, N, Z, B, W)
LEFT, RIGHT = RIG["LEFT"][-2], RIG["RIGHT"][-2]


def stamp(bank, ids, u, pair=0):
    z = int(bank.page[ids[u], pair])
    if not z:
        return None
    i = (z & 0xFFFFFFFF) - 1
    return [int(2 * bank.a.names[i // 2] + i % 2), z >> 32]


def observe(bank, ids):
    return {u: EXP["assay"](bank, ids, u) for u in PANEL}


def take(width, guard):
    cases, flights, panels = {}, {}, {}
    for turn in (1, -1):
        mesh, ids, _ = RIG["mounting"](width, turn, "flight", None)
        hand, stock = mesh.hand.copy(), mesh.stock.copy()
        hand[ids[N]] = LAB["peers"](N).index(D)
        stock[ids[Z]] = 0
        for first in (LEFT, RIGHT):
            priority = mesh.priority.copy()
            if first == LEFT:
                priority[ids[J], :2] = (ids[LEFT], ids[RIGHT])
            assert priority[ids[J], 0] == ids[first]
            for armed in (1,) if guard else (0, 1):
                mask = mesh.mask.copy()
                mask[ids[X]] = 4 if guard else 0
                mask[ids[J]], mask[ids[LEFT]] = armed, 2 * armed
                mount = replace(
                    mesh, hand=hand, stock=stock, mask=mask, priority=priority
                )
                start = LAB["SP"]["Settlement"](mount).advance()
                assert start.settled and not LAB["book"](start)
                initial = observe(start, ids)
                assert panels.setdefault("opening", initial) == initial
                for label, inputs in (("far", (1940, W)), ("near", (N, N))):
                    funds = [ids[u] for u in inputs]
                    bank = LAB["reserve"](start, funds)
                    LAB["admit"](bank, funds)
                    before = LAB["book"](bank)
                    assert bank.settled and not set(before).intersection(RIG["PANEL"])
                    route = RIG["READ"]["path_of"](before, inputs[0])
                    raw = EXP["RIG"]["serialize"](before, route)
                    assert flights.setdefault(f"{turn}/{label}", raw) == raw
                    panel = observe(bank, ids)
                    assert panels.setdefault(label, panel) == panel
                    for delay, steps in (
                        ("joint", ((T, D),)),
                        ("earlyT", ((T,), (D,))),
                        ("earlyD", ((D,), (T,))),
                    ):
                        trial = LAB["reserve"](bank, [ids[T], ids[D]])
                        for group in steps:
                            LAB["admit"](trial, [ids[u] for u in group])
                            assert trial.settled
                        assert trial.credit[ids[X]] == 1 and trial.debit[ids[X]] == 0
                        cases[f"{turn}/{label}/{first}/{armed}/{delay}"] = {
                            "books": RIG["words_since"](trial, ids, before),
                            "written": stamp(trial, ids, J),
                            "delivered": stamp(trial, ids, X),
                        }
    return {"panels": panels, "flights": flights, "cases": cases}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for guarded, name in ((True, "guard"), (False, "location")):
        data = take(3, guarded)
        assert data == take(4, guarded)
        packed = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(packed, mtime=0))
        assert packed == gzip.decompress(path.read_bytes())
        print(
            len(data["cases"]),
            "comparisons of two sign locations and three probe orders.",
        )
