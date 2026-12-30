"""Acquire the 18 higher source purchases, following each by its separate single free probe."""
from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
LAB, A, shot, weak = (PREVIOUS[k] for k in ("LAB","A","shot","weak"))
METER = PREVIOUS["METER"]


def capture():
    data = LAB["F"]["calibration"]()[0]
    old = LAB["F"]["BASE"]["load_file"](METER.parents[1] / "books.json.gz")
    enrolled = LAB["F"]["BASE"]["load_file"](METER / "books.json.gz")["roster"]
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    result = None
    for reverse in (False,True):
        bank,source = shot(quiet,5,97,reverse=reverse)
        panel = data["panels"]["97"]
        assert source==panel["source"]
        clear = weak(bank,panel["trials"][LAB["F"]["WEAK"]],reverse)
        origin,centre = shot(clear,0,1,reverse=reverse)
        assert centre==old["books"]["97"]["flights"]["0"]
        opening = [shot(origin,364,n,reverse=reverse,first=True)[1] for n in (1,2)]
        participants = {u for tape in opening for u in tape}
        before,after,labels = {},{},{}
        for u in (5,12,25):
            for n in range(25,31):
                funded,paid = shot(origin,u,n,reverse=reverse)
                assert funded.funding_log[u,int(origin.credit[u]+origin.debit[u])][-1]==n
                final,free = shot(funded,12,1,reverse=reverse)
                assert final.funding_log[12,int(funded.credit[12]+funded.debit[12])][-1]==1
                raw = json.dumps([paid,free],sort_keys=True,separators=(",",":")).encode()
                key = hashlib.sha256(raw).hexdigest()[:16]
                assert key not in labels
                before[key],after[key],labels[key] = paid,free,[u,n]
                participants.update(paid)
                participants.update(free)
        extra = {u:[mesh.near[int(u)].tolist(),mesh.priority[int(u)].tolist()]
                 for u in participants-set(enrolled)}
        report = {"source_books":before,"probe_books":after,"funding":labels,
                  "station364":opening,"enrolled":extra}
        if reverse:
            assert result==report
        else:
            result=report
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes new books.")
    assert (HERE/"forecast.json").is_file()
    raw = json.dumps(capture(),sort_keys=True,separators=(",",":")).encode()
    path=HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced all 18 higher-budget dual purchases, including the two independent vacancy bids.")
