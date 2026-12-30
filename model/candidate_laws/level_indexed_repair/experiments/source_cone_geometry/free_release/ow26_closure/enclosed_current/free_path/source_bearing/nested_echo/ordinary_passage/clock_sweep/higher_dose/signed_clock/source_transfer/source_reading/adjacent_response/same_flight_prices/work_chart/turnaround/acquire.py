"""Acquire both locally triggered returns and their cleared, blank and unqueried controls."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
LAB=run_path(str(HERE.parent/"source_meter/acquire.py"))["LAB"]
A,shot,weak,F=LAB["A"],LAB["shot"],LAB["weak"],LAB["F"]


def pages(bank,opening):
    ends=bank.credit+bank.debit
    cuts=opening.credit+opening.debit
    return {str(u):bank.words(u)[cuts[u]:].tobytes().hex() for u in map(int,np.flatnonzero(ends!=cuts))}


def mark(bank,u):
    return [int(bank.credit[u]+bank.debit[u]),int(bank.credit[u])]


def capture():
    prior=F["calibration"]()[0]
    old=F["BASE"]["load_file"](F["HERE"]/"books.json.gz")
    mesh=A["prepare"](202,seed=1477)
    residents=np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    blank=A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        activated,source=shot(blank,5,97,reverse=reverse)
        assert source==prior["panels"]["97"]["source"]
        science=weak(activated,prior["panels"]["97"]["trials"]["18/1/1"],reverse)
        opening,first=shot(science,0,1,reverse=reverse)
        assert first==old["books"]["97"]["flights"]["0"]
        queried,question=shot(opening,5,1,reverse=reverse)
        opening_marks={str(u):mark(opening,u) for u in (5,18,35)}
        assert queried.funding_log[5,opening_marks["5"][0]][-1]==1
        silent=shot(opening,5,0,reverse=reverse)[1]
        arms={}
        for b,from_home,forward_home in ((18,7,35),(35,18,52)):
            remote_only=shot(opening,b,1,reverse=reverse)[1]
            delayed,reply=shot(queried,b,1,reverse=reverse)
            bank=A["reserve"](opening,{5:1,b:1})
            A["advance_reserved"](bank,[5],limit=0)
            while bank.debit[b]==opening.debit[b]:
                assert not bank.settled
                bank.advance(limit=1,reverse=reverse)
            before=pages(bank,opening)
            received=3+mesh.priority[b].tolist().index(from_home)
            forwarded=mesh.near[b].tolist().index(forward_home)
            assert bytes.fromhex(before[str(b)])==bytes([received,forwarded])
            at={str(u):mark(bank,u) for u in (5,b)}
            assert at[str(b)]==mark(queried,b)
            A["advance_reserved"](bank,[b],limit=0)
            assert bank.funding_log[b,at[str(b)][0]][-1]==1
            assert delayed.funding_log[b,at[str(b)][0]][-1]==1
            bank.advance(reverse=reverse)
            assert bank.settled and not bank.remaining
            arms[str(b)]={"remote_only":remote_only,"separate_reply":reply,
                          "prompt":pages(bank,opening),"delayed":pages(delayed,opening),
                          "prompt_prefix":before,"prompt_release":at,"delayed_release":
                          {str(u):mark(queried,u) for u in (5,b)}}
        record=dict(opening_marks=opening_marks,silent=silent,question=question,arms=arms)
        if not reverse:
            baseline=record
        else:
            assert baseline==record
    return baseline


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(capture(),sort_keys=True,separators=(",",":")).encode()
    path=HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced both locally triggered returns, both delayed arms and standalone controls in both orders.")
