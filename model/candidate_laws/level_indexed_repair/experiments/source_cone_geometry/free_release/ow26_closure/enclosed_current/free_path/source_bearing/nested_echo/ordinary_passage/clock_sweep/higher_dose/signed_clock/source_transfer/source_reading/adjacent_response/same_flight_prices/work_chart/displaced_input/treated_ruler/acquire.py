"""Price independent complete copies after the actual six-unit displacement at 18."""
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
LAB=run_path(str(HERE.parent/"acquire.py"))
A,source_lab,shot,weak,spend=(LAB[k] for k in ("A","LAB","shot","weak","spend"))


def acquire():
    F=source_lab["F"]
    panel=F["calibration"]()[0]["panels"]["97"]
    opening_flight=F["BASE"]["load_file"](LAB["METER"].parents[1]/"books.json.gz")["books"]["97"]["flights"]["0"]
    previous=F["BASE"]["load_file"](HERE.parent/"books.json.gz")["cases"]["18/6"]
    mesh=A["prepare"](202,seed=1477)
    residents=np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    reference=None
    for reverse in (False,True):
        bank,source=shot(quiet,5,97,reverse=reverse)
        assert source==panel["source"]
        weak_bank=weak(bank,panel["trials"][F["WEAK"]],reverse)
        before,flight=shot(weak_bank,0,1,reverse=reverse)
        assert flight==opening_flight
        arms,seen={},set()
        for label,prior in (("away","7/minus"),("toward","7/plus")):
            grants={int(u):n for u,n in previous[prior]["funding"].items()}
            treated,word,entry=spend(before,grants,reverse)
            assert entry==previous[prior]["funding"] and word==previous[prior]["purchase"]
            _,released=shot(treated,18,1,reverse=reverse)
            assert released==previous[prior]["flights"]["18"]
            vacancy=shot(treated,194,1,reverse=reverse)[1]
            prices={}
            for n in (6,12,24):
                group={}
                for u in (5,7,18,35):
                    end,tape=shot(treated,u,n,reverse=reverse)
                    assert end.funding_log[u,int(treated.credit[u]+treated.debit[u])][-1]==n
                    group[str(u)]=tape
                    seen.update(tape)
                prices[str(n)]=group
            seen.update(word)
            seen.update(released)
            seen.update(vacancy)
            arms[label]={"treatment":word,"grant_at_18":released,"vacancy":vacancy,"prices":prices}
        enrolled={u:[mesh.near[int(u)].tolist(),mesh.priority[int(u)].tolist()] for u in seen}
        result={"arms":arms,"enrolled":enrolled}
        if reverse:
            assert result==reference
        else:
            reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes new journals.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path=HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced 24 independent post-treatment purchases and both vacancy and first-flight controls.")
