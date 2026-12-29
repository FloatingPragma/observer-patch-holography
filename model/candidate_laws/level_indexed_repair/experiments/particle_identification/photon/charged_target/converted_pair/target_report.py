"""Read the target's own date on the joint receiver, with three reporting controls."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LOC = run_path(str(HERE / "location.py"))
RIG, LAB = LOC["RIG"], LOC["LAB"]
T, D, N, Z, J, X, W, LEFT, RIGHT = (
    LOC[k] for k in ("T", "D", "N", "Z", "J", "X", "W", "LEFT", "RIGHT")
)
C, M, V, A = 32676887, 32676880, 32676977, 32676979


def instrument(width, turn, first, marks):
    mesh, ids, _ = RIG["mounting"](width, turn, "flight", None)
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    mask, priority = mesh.mask.copy(), mesh.priority.copy()
    hand[ids[N]] = LAB["peers"](N).index(D)
    stock[ids[Z]] = stock[ids[C]] = stock[ids[V]] = 0
    hand[ids[M]] = LAB["peers"](M).index(C)
    hand[ids[C]] = LAB["peers"](C).index(T)
    if first == LEFT:
        priority[ids[J], :2] = (ids[LEFT], ids[RIGHT])
    if marks != "silent":
        mask[ids[M]], mask[ids[C]] = 1, 2
    if marks == "guard":
        mask[ids[A]] = 4
    return replace(mesh, hand=hand, stock=stock, priority=priority, mask=mask), ids


def prime(mesh, ids):
    base = LAB["SP"]["Settlement"](mesh).advance()
    assert base.settled and not LAB["book"](base)
    grants = [ids[M], ids[M]]
    start = LAB["reserve"](base, grants)
    LAB["admit"](start, grants)
    assert start.settled and start.stock[ids[C]] == 1
    assert start.hand[ids[M]] == LAB["peers"](M).index(RIG["LEFT"][4])
    return start, ids


def take(width):
    original = RIG["READ"]["load"](HERE / "location.json.gz")
    starts, rows = {}, {}
    for turn in (1, -1):
        for first in (LEFT, RIGHT):
            for marks in ("guard", "plain", "silent"):
                base, ids = prime(*instrument(width, turn, first, marks))
                initial = LAB["book"](base)
                assert starts.setdefault(marks, initial) == initial
                for label, inputs in (("far", (1940, W)), ("near", (N, N))):
                    grants = [ids[u] for u in inputs]
                    bank = LAB["reserve"](base, grants)
                    LAB["admit"](bank, grants)
                    assert bank.settled
                    before = LAB["book"](bank)
                    history = RIG["words_since"](bank, ids, initial)
                    route = RIG["READ"]["path_of"](history, inputs[0])
                    raw = RIG["EXP"]["RIG"]["serialize"](history, route)
                    assert original["flights"][f"{turn}/{label}"] == raw
                    panel = LOC["observe"](bank, ids)
                    assert panel == {
                        int(u): r for u, r in original["panels"][label].items()
                    }
                    for order, groups in (
                        ("joint", ((C, D),)),
                        ("earlyT", ((C,), (D,))),
                        ("earlyD", ((D,), (C,))),
                    ):
                        trial = LAB["reserve"](bank, [ids[C], ids[D]])
                        for group in groups:
                            LAB["admit"](trial, [ids[u] for u in group])
                            assert trial.settled
                        assert trial.credit[ids[X]] == 1 and trial.debit[ids[X]] == 0
                        rows[f"{turn}/{label}/{first}/{marks}/{order}"] = {
                            "reports": RIG["words_since"](trial, ids, before),
                            "pages": {
                                u: LOC["stamp"](trial, ids, u) for u in (C, T, A, J, X)
                            },
                        }
    return {"primers": starts, "cases": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    packed = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "target.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(packed, mtime=0))
    assert packed == gzip.decompress(path.read_bytes())
    print(len(data["cases"]), "target reports matched on two physical collars.")
