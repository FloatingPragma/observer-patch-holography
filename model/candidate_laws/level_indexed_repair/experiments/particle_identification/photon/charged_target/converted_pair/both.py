"""Report T and D's own dates to one receiver on the same unmarked exposure."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "target_report.py"))
LOC, RIG, LAB = BASE["LOC"], BASE["RIG"], BASE["LAB"]
T, D, C, J, X, N, A, W = (BASE[k] for k in ("T", "D", "C", "J", "X", "N", "A", "W"))
B, U = RIG["B"], RIG["RIGHT"][0]
SITES = (T, B, D, N, J, X)
GRANTS = {
    "flight": (1940,),
    "local": (B,),
    "divert": (1940,),
    "quiet": (),
    "direct": (T, D),
}
PROBES = {
    "together": ((C, W),),
    "left": ((C,),),
    "right": ((W,),),
    "leftFirst": ((C,), (W,)),
    "rightFirst": ((W,), (C,)),
}


def prices(bank, ids):
    # T, D and B have no scientific label. N and W supply two of the
    # reporter marks, so retain both high fields on their own task assays.
    panel = {}
    for u in (T, D, B, N, W):
        i = ids[u]
        test = LAB["reserve"](bank, [i, i])
        assert not LAB["ATTEMPT"](test, i)
        for cost in (1, 2):
            LAB["admit"](test, [i], limit=0)
            if LAB["ATTEMPT"](test, i):
                word = int(test.words(i)[-1])
                v = LAB["peers"](u)[word % 8]
                panel[u] = [cost, word, int(test.words(ids[v])[-1])]
                break
        assert u in panel
    return panel


def expose(width, turn, case, guards):
    mesh, ids = BASE["instrument"](width, turn, BASE["RIGHT"], "plain")
    stock, hand, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stock[ids[W]] = 1
    hand[ids[W]] = LAB["peers"](W).index(N)
    mask[ids[W]], mask[ids[N]] = 8, 16
    for u in (A, U):
        mask[ids[u]] = 4 * int(u in guards)
    if case in ("quiet", "divert"):
        hand[ids[T]] = LAB["peers"](T).index(A)
    if case == "divert":
        hand[ids[B]] = LAB["peers"](B).index(D)
    if case == "quiet":
        hand[ids[D]] = LAB["peers"](D).index(U)
        stock[ids[N]] = 1
    if case == "direct":
        stock[ids[B]] = 0
    mesh = replace(mesh, hand=hand, stock=stock, mask=mask)
    start, ids = BASE["prime"](mesh, ids)
    primer = LAB["book"](start)
    initial = prices(start, ids)
    grants = [ids[u] for u in GRANTS[case]]
    bank = LAB["reserve"](start, grants)
    LAB["admit"](bank, grants)
    assert bank.settled
    science = RIG["words_since"](bank, ids, primer)
    assert all(w < 8 for stream in science.values() for w in bytes.fromhex(stream))
    if case in ("flight", "divert", "local"):
        first = GRANTS[case][0]
        path = RIG["READ"]["path_of"](science, first)
        science = RIG["EXP"]["RIG"]["serialize"](science, path)
    assert not any(bank.page[ids[u]].any() for u in SITES)
    return bank, ids, [primer, initial, science, prices(bank, ids)]


def take(width):
    exposures, reports = {}, {}
    for turn in (1, -1):
        for case in GRANTS:
            for name, guards in (
                ("both", (A, U)),
                ("A", (A,)),
                ("U", (U,)),
                ("neither", ()),
            ):
                if name != "both" and case != "flight":
                    continue
                bank, ids, records = expose(width, turn, case, guards)
                assert exposures.setdefault(f"{turn}/{case}", records) == records
                before = LAB["book"](bank)
                for order, steps in PROBES.items():
                    trial = LAB["reserve"](bank, [ids[C], ids[W]])
                    for step in steps:
                        LAB["admit"](trial, [ids[u] for u in step])
                        assert trial.settled
                    assert trial.credit[ids[X]] == int(order not in ("left", "right"))
                    assert trial.debit[ids[X]] == 0
                    suffix = RIG["words_since"](trial, ids, before)
                    pages = {
                        u: [LOC["stamp"](trial, ids, u, pair) for pair in (0, 9)]
                        for u in (C, N, T, D, A, U, J, X)
                    }
                    reports[f"{turn}/{case}/{name}/{order}"] = [suffix, pages]
    return {"exposures": exposures, "reports": reports}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    packed = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "both.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(packed, mtime=0))
    assert packed == gzip.decompress(path.read_bytes())
    print(len(data["reports"]), "single and paired probes agree on both collars.")
