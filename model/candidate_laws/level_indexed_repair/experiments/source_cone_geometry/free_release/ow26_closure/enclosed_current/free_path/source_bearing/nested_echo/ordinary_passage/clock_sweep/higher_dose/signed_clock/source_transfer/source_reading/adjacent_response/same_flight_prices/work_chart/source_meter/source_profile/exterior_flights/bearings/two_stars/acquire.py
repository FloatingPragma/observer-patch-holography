"""Deliver two separately purchased free signals without resetting the receiver."""
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent/"acquire.py"))
D = run_path(str(HERE/"forecast.py"))
A, E, F = P["A"], P["E"], P["F"]


def pair(source, emitters, reverse):
    bank = A["reserve"](source,dict(Counter(emitters)))
    opening = bank.credit+bank.debit
    start = int(bank.credit[18])
    shots = []
    for u in emitters:
        assert bank.settled
        cut = bank.credit+bank.debit
        A["advance_reserved"](bank,{u:1},reverse=reverse)
        assert bank.settled and bank.funding_log[u,int(cut[u])][-1]==1
        shots.append(dict(grant=[u,int(cut[u]),1],books=P["suffix"](bank,cut),credit18=int(bank.credit[18])))
    assert not bank.remaining
    full = P["suffix"](bank,opening)
    joined = {}
    for shot in shots:
        for home, word in shot["books"].items():
            joined[home] = joined.get(home, "") + word
    assert full == joined
    return dict(opening18=start,shots=shots,journal18=full.get("18",""))


def acquire(sequences=None, *, follow=None):
    if sequences is None:
        sequences = {"/".join(map(str, emitters)): emitters for emitters in D["PAIRS"]}
    frozen = json.loads((HERE/"forecast.json").read_text())
    profiles = P["load"](HERE.parent.parent.parent/"books.json.gz")
    outside = P["load"](HERE.parent.parent/"books.json.gz")
    panel = F["calibration"]()[0]["panels"]["97"]
    old = P["load"](F["HERE"]/"books.json.gz")["books"]["97"]["flights"]["0"]
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        base,word = E["shot"](quiet,5,97,reverse=reverse)
        assert word == panel["source"]
        grown = E["weak"](base,panel["trials"][F["WEAK"]],reverse)
        opened,word = E["shot"](grown,0,1,reverse=reverse)
        assert word == old
        rows,seen = {},set()
        for case in P["DESIGN"]["CASES"]:
            funds = {u:n for u,n in zip((5,12,25,35,27),case) if n}
            source,science,admission = E["spend"](opened,funds,reverse)
            if case == P["DESIGN"]["FLIGHTS"]["EQUIVALENT"]:
                assert science == outside["replacement"]
            else:
                key, = [k for k,v in profiles["cases"].items() if v["funding"]==admission]
                assert science == profiles["cases"][key]["science"]
            if follow is not None:
                follow(source, P["DESIGN"]["FLIGHTS"]["label"](case), reverse)
            scenarios = {}
            for name, emitters in sequences.items():
                run = pair(source,emitters,reverse)
                for shot in run["shots"]:
                    seen.update(shot["books"])
                scenarios[name] = run
            rows[P["DESIGN"]["FLIGHTS"]["label"](case)] = scenarios
        assert rows.keys() == frozen.keys()
        data = dict(pairs=rows,roster={u:[mesh.near[int(u)].tolist(),mesh.priority[int(u)].tolist()]
                                      for u in sorted(seen)})
        if reverse:
            assert data==baseline
        else:
            baseline=data
    return baseline


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates the paired archive.")
    raw = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path = HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("All 24 free emissions and twelve continuous receiver histories repeated under both service orders.")
