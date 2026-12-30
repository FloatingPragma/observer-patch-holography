"""Add one isolated paid pilot to the line; retain the established O-only branch."""
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "counts.py"))
A = BASE["A"]
T, P, Y, N = [A[k] for k in ("T", "P", "Y", "N")]
Z = 33358343
DOSES = {**BASE["DOSES"], "P": ((P, 1),), "Y": ((Y, 1),), "Z": ((Z, 1),)}


def fourth(cut, input_site):
    """Same commissioned line and setup clearance. Bid at Z before the first inquiry."""
    crew = A["LINE"]
    K = A["K"]
    roster = {v for u in (*crew,K,Z) for v in (u,*A["G"]["PEERS"](u))}
    lab = A["FLIGHT"]["Lab"](A["FLIGHT"]["clone"](cut.b, cut.ids, roster=roster),cut.ids)
    b = lab.b
    lab.park(P)
    for u in (*crew,K,Z):
        if b.stock[lab.ids[u]] == 0:
            lab.funds(u,1)
        assert b.stock[lab.ids[u]] == 1
    old = b.credit+b.debit
    if input_site is not None:
        lab.funds(input_site,1)
    while True:
        done = True
        for u in crew:
            n = int(b.stock[lab.ids[u]])-1
            if n > 0:
                lab.command([lab.ids[u]]*n)
                done = False
        if done:
            break
    for u in (K,Z):
        lab.funds(u,3)
        lab.command([lab.ids[u]]*3)
    setup = lab.pages(old)
    start = b.credit+b.debit
    i = lab.ids[Z]
    trial = np.asarray([i],dtype=np.int32)
    status = lab.engine.mounted(ctypes.byref(lab.view),b.a.sink,b.a.bea,b.front.shape[1],
                                trial.ctypes.data,1)
    assert status in (0,8)
    if status == 8:
        lab.funds(Z,1)
        lab.command([i])
    return dict(setup=setup,price=int(status==8),receipt=lab.ticket(Z),job=lab.pages(start))


def campaign(width,sense):
    flight,cuts = A["flight"](width,sense)
    line = {k:A["survey"](cuts[P],P,"line",dose,extra=(Z,)) for k,dose in DOSES.items()}
    # Reuse all other branch purchases from counts.json.gz on the same cut.
    branch = {k:A["survey"](cuts[P],P,"branch",DOSES[k]) for k in ("P","Y","Z")}
    controls = {k:fourth(cuts[P],u) for k,u in (("empty",None),("T",T),("Z",Z))}
    return dict(flight=flight,line=line,branch=branch,fourth=controls)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([],["--record"])
    panels = {}
    for width,sense in ((3,1),(4,-1)):
        panels[f"{width}/{sense}"] = campaign(width,sense)
        print(width,sense,flush=True)
    raw = json.dumps(panels,sort_keys=True,separators=(",",":")).encode()
    target = HERE / "receipts.json.gz"
    if sys.argv[1:] and not target.exists():
        target.write_bytes(gzip.compress(raw,mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
