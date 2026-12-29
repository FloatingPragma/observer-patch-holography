"""Let the two late reports travel freely to a common empty receiver."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXP = run_path(str(HERE / "acquire.py"))
LAB, READ = EXP["LAB"], EXP["READ"]
T, B, D, N, W = (EXP[k] for k in ("T", "B", "D", "N", "W"))
J, X, CLOSE = 32674328, 32674335, 32674330
LEFT = (32676979, 32676982, 32676977, 32676880, 32674313, 32674318, 32674317, J)
RIGHT = (32676889, 32676866, 32676871, 32676864, 32674305, 32674310, 32674307, J)
TRAP = 32674309
PANEL = (*LEFT[:-1], *RIGHT[:-1], J, X, CLOSE, W, TRAP)
CASES = ("flight", "miss", "last", "blank", "capture", *EXP["STANDARDS"])


def words_since(bank, ids, before):
    return {
        u: bank.words(ids[u])[len(bytes.fromhex(before.get(u, ""))) :].tobytes().hex()
        for u, raw in LAB["book"](bank).items()
        if before.get(u, "") != raw
    }


def mounting(width, turn, case, block):
    mesh, ids, rail, grants = EXP["opening"](width, turn, case)
    assert not (set(rail) & set(PANEL))
    h, s = mesh.hand.copy(), mesh.stock.copy()
    for u in PANEL:
        assert tuple(int(k) for k in mesh.priority[ids[u]] if k >= 0) == tuple(
            ids[v] for v in READ["inbound"](u)
        )
        s[ids[u]] = int(u not in (J, X, W, TRAP, block))
    if block == J:
        s[ids[J]] = 1
    for path in (LEFT, RIGHT, (J, X), (CLOSE, X)):
        for u, v in zip(path, path[1:]):
            h[ids[u]] = LAB["peers"](u).index(v)
    return replace(mesh, hand=h, stock=s), ids, grants


def science(width, turn, case, block):
    mesh, ids, grants = mounting(width, turn, case, block)
    bank = LAB["SP"]["Settlement"](mesh).advance()
    assert bank.settled and not LAB["book"](bank)
    funds = [ids[u] for u in grants]
    bank = LAB["reserve"](bank, funds)
    LAB["admit"](bank, funds)
    assert bank.settled
    before = LAB["book"](bank)
    assert not set(before).intersection(PANEL)
    if case in ("flight", "capture", "last", "miss"):
        route = READ["path_of"](before, grants[0])
        prefix = EXP["RIG"]["serialize"](before, route)
    else:
        prefix = before
    return bank, ids, before, prefix


def take(width):
    data = {"flights": {}, "panels": {}, "trials": {}}
    for turn in (1, -1):
        for case in CASES:
            blocks = (None, LEFT[3], RIGHT[3], J) if case == "flight" else (None,)
            for block in blocks:
                bank, ids, before, prefix = science(width, turn, case, block)
                assert data["flights"].setdefault(f"{turn}/{case}", prefix) == prefix
                panel = {u: EXP["assay"](bank, ids, u) for u in PANEL}
                assert data["panels"].setdefault(str(block), panel) == panel
                for probes in ((), (T,), (D,), (T, D)):
                    funding = [ids[u] for u in probes]
                    child = LAB["reserve"](bank, [*funding, ids[CLOSE]])
                    LAB["admit"](child, funding)
                    assert child.settled
                    assert not child.credit[ids[CLOSE]] and not child.debit[ids[CLOSE]]
                    LAB["admit"](child, [ids[CLOSE]], limit=0)
                    assert LAB["paid"](child, ids, CLOSE) is not None
                    suffix = words_since(child, ids, before)
                    key = f"{turn}/{case}/{block}/{len(probes)}-{int(D in probes)}"
                    data["trials"][key] = suffix
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    packed = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "joint.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(packed, mtime=0))
    assert packed == gzip.decompress(path.read_bytes())
    print(len(data["trials"]), "free reporter runs agreed across both collars.")
