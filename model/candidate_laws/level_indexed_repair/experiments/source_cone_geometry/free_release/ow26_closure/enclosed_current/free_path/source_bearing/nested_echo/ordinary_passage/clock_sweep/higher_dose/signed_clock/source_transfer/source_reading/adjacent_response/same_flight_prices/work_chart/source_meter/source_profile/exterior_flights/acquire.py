"""Repeat each cleared preparation and release two independent exterior grants."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
R=run_path(str(HERE.parent/"acquire.py"))
A,shot,weak,spend=(R[k] for k in ("A","shot","weak","spend"))
F=R["LAB"]["F"]


def capture():
    prior=F["BASE"]["load_file"](HERE.parent/"books.json.gz")
    data=F["calibration"]()[0]
    old=F["BASE"]["load_file"](F["HERE"]/"books.json.gz")
    mesh=A["prepare"](202,seed=1477)
    population=np.zeros_like(mesh.stock)
    population[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=population,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        activated,signed=shot(quiet,5,97,reverse=reverse)
        prepared=data["panels"]["97"]
        assert signed==prepared["source"]
        science=weak(activated,prepared["trials"][F["WEAK"]],reverse)
        opening,first=shot(science,0,1,reverse=reverse)
        assert first==old["books"]["97"]["flights"]["0"]
        flights={}
        roster={}
        for key,row in [*prior["cases"].items(),("replacement-at-27",{"funding":{"5":4,"25":1,"27":1}})]:
            wallet={int(site):count for site,count in row["funding"].items()}
            trial,source,grants=spend(opening,wallet,reverse) if wallet else (opening,{},{})
            assert grants==row["funding"]
            if key=="replacement-at-27":
                replacement=source
            else:
                assert source==row["science"]
            flights[key]={}
            for u in (7,52):
                bank,tape=shot(trial,u,1,reverse=reverse)
                assert bank.settled and bank.funding_log[u,int(trial.credit[u]+trial.debit[u])][-1]==1
                flights[key][str(u)]=tape
                for v in map(int,tape):
                    roster[str(v)]=[mesh.near[v].tolist(),mesh.priority[v].tolist()]
        for v in map(int,replacement):
            roster[str(v)]=[mesh.near[v].tolist(),mesh.priority[v].tolist()]
        result=dict(flights=flights,replacement=replacement,roster=roster)
        if not reverse:
            reference=result
        else:
            assert result==reference
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    assert (HERE/"forecast.json.gz").is_file()
    raw=json.dumps(capture(),sort_keys=True,separators=(",",":")).encode()
    out=HERE/"books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(out.read_bytes())==raw
    print("Reproduced 436 independently launched free paths and the source-replacement control in both orders.")
