"""Admit each balanced or biased bundle together; fork its cleared bank for each free release."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
METER = HERE.parents[1]
LAB = run_path(str(METER/"acquire.py"))
A,shot,weak = LAB["A"],LAB["shot"],LAB["weak"]


def spend(opening,grants,reverse):
    before = opening.credit+opening.debit
    bank = A["reserve"](opening,grants)
    A["advance_reserved"](bank,grants,reverse=reverse)
    assert bank.settled and not bank.remaining
    funding = {}
    for u,n in grants.items():
        amount = bank.funding_log[u,int(before[u])][-1]
        assert amount==n
        funding[str(u)] = amount
    touched = np.flatnonzero((bank.credit+bank.debit)!=before)
    books = {str(u):bank.words(int(u))[before[u]:].tobytes().hex() for u in touched}
    return bank,books,funding


def acquire():
    forecast = json.loads((HERE/"forecast.json").read_text())
    calibration = LAB["F"]["calibration"]()[0]
    old = LAB["F"]["BASE"]["load_file"](METER.parents[1]/"books.json.gz")
    enrolled = LAB["F"]["BASE"]["load_file"](METER/"books.json.gz")["roster"]
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    reference=None
    for reverse in (False,True):
        bank,source=shot(quiet,5,97,reverse=reverse)
        panel = calibration["panels"]["97"]
        assert source==panel["source"]
        cleared=weak(bank,panel["trials"][LAB["F"]["WEAK"]],reverse)
        opening,first=shot(cleared,0,1,reverse=reverse)
        assert first==old["books"]["97"]["flights"]["0"]
        reports={}
        participating=set()
        for label,arms in forecast["cases"].items():
            home=int(label.split("/")[0])
            cases={}
            for arm,spec in arms.items():
                grants={int(u):n for u,n in spec["funding"].items()}
                funded,paid,entry=spend(opening,grants,reverse)
                flights={}
                for u in (home,12):
                    end,tape=shot(funded,u,1,reverse=reverse)
                    assert end.funding_log[u,int(funded.credit[u]+funded.debit[u])][-1]==1
                    flights[str(u)]=tape
                    participating.update(tape)
                cases[arm]={"purchase":paid,"flights":flights,"funding":entry}
                participating.update(paid)
            reports[label]=cases
        extra={u:[mesh.near[int(u)].tolist(),mesh.priority[int(u)].tolist()]
               for u in participating-set(enrolled)}
        result={"cases":reports,"enrolled":extra}
        if reverse:
            assert reference==result
        else:
            reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes the new journals.")
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path=HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced 48 simultaneous input bundles and 96 separately released free probes in both orders.")
