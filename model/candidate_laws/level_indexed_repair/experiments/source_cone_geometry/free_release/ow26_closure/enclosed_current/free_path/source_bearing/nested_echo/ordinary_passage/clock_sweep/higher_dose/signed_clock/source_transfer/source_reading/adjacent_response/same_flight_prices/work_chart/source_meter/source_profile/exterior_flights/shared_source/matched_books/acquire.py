"""Release sixteen independently purchased probes, including four journeys ending outside all watched homes."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE/"forecast.py"))
L = run_path(str(HERE.parent/"acquire.py"))
A, meter, words = L["A"], L["balance"], L["words"]
WATCH = (*F["HOMES"],67)


def follow(source, mesh, reverse):
    probe = A["reserve"](source,{27:1})
    start = probe.credit+probe.debit
    purchase = meter["admit"](probe,27,1)
    while not probe.settled and all(probe.credit[u]==source.credit[u] for u in WATCH):
        probe.advance(limit=1,reverse=reverse)
    reached = [u for u in WATCH if probe.credit[u]!=source.credit[u]]
    assert len(reached)<=1
    prefix = words(probe,start)
    receipt = None
    next_issue = {}
    if reached:
        stop, = reached
        receipt = [stop,int(probe.credit[stop]),int(probe.debit[stop])]
        then = probe.credit+probe.debit
        while not probe.settled and probe.debit[stop]==receipt[2]:
            probe.advance(limit=1,reverse=reverse)
        next_issue = words(probe,then)
    probe.advance(reverse=reverse)
    assert probe.settled and not probe.remaining
    full = words(probe,start)
    doors = {k:[mesh.near[int(k)].tolist(),mesh.priority[int(k)].tolist()] for k in full}
    return dict(purchase=purchase,prefix=prefix,receipt=receipt,next_issue=next_issue,full=full),doors


def acquire():
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    opening_records = L["F"]["calibration"]()[0]["panels"]["97"]
    initial = L["load"](L["F"]["HERE"]/"books.json.gz")
    earlier = F["calibrations"]()
    for reverse in (False,True):
        activated,tape = L["shot"](quiet,5,97,reverse=reverse)
        assert tape==opening_records["source"]
        prepared=L["weak"](activated,opening_records["trials"][L["F"]["WEAK"]],reverse)
        opening,tape=L["shot"](prepared,0,1,reverse=reverse)
        assert tape==initial["books"]["97"]["flights"]["0"]
        trials,roster=[],{}
        for amounts in F["PANELS"][0]+F["PANELS"][1]:
            wallet = {u:n for u,n in zip(F["HOMES"],amounts,strict=True) if n}
            source,science,funding=L["spend"](opening,wallet,reverse)
            assert funding=={str(k):v for k,v in wallet.items()} and science==earlier[amounts][0]
            trial,contacts=follow(source,mesh,reverse)
            trials.append(dict(funding=funding,science=science,**trial))
            roster.update(contacts)
        result=dict(trials=trials,roster=roster)
        if reverse:
            assert result==reference
        reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates new books.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    target=HERE/"books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(target.read_bytes())==raw
    print("Sixteen complete native flights agree under both ordinary service orders.")
