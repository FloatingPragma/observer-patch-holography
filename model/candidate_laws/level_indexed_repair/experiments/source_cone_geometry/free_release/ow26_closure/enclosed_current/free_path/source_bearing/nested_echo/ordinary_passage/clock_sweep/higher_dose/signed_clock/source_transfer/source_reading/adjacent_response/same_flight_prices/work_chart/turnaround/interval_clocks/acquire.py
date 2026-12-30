"""Run the two registered purchases, source surveys and free releases in each service order."""
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE/"forecast.py"))
PROFILE = TEST["PROFILE"]
R = run_path(str(PROFILE/"acquire.py"))
A, LAB, shot, weak, spend = (R[k] for k in ("A","LAB","shot","weak","spend"))


def acquire():
    calibration = LAB["F"]["calibration"]()[0]["panels"]["97"]
    old = LAB["F"]["BASE"]["load_file"](R["PURCHASE"]["METER"].parents[1]/"books.json.gz")
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        prepared, tape = shot(quiet,5,97,reverse=reverse)
        assert tape == calibration["source"]
        base = weak(prepared,calibration["trials"][LAB["F"]["WEAK"]],reverse)
        opening, tape = shot(base,0,1,reverse=reverse)
        assert tape == old["books"]["97"]["flights"]["0"]
        def survey(bank):
            return {str(u): R["first_exterior"](bank,u,mesh,reverse)[0] for u in R["INTERIOR"]}
        initial = survey(opening)
        trials = []
        homes = set(R["INTERIOR"]) | set(R["EXTERIOR"])
        for amounts in TEST["LOADS"]:
            grants = {u:n for u,n in zip(R["INTERIOR"],amounts,strict=True) if n}
            cleared, science, funding = spend(opening,grants,reverse)
            assert funding == {str(u):n for u,n in grants.items()}
            questions = survey(cleared)
            bank, tape = shot(cleared,7,1,reverse=reverse)
            pos = int(cleared.credit[7]+cleared.debit[7])
            assert bank.settled and bank.funding_log[7,pos][-1] == 1
            homes.update(map(int,science))
            homes.update(map(int,tape))
            trials.append(dict(science=science,funding=funding,questions=questions,flight=tape))
        result = dict(initial=initial,trials=trials,
                      enrolled={str(u):[mesh.near[u].tolist(),mesh.priority[u].tolist()] for u in homes})
        if reverse:
            assert result == reference
        else:
            reference = result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    assert (HERE/"forecast.json").is_file()
    data = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    out = HERE/"books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as file:
            file.write(gzip.compress(data,mtime=0))
    assert gzip.decompress(out.read_bytes()) == data
    print("Reproduced both source measurements and independent free flights, in both service orders.")
