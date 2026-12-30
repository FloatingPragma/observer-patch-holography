"""Weigh and withdraw the single mobile unit at named receipts on the native free passage."""
from dataclasses import replace
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE/"forecast.py"))
LAB = run_path(str(HERE.parent/"acquire.py"))
R, A, shot, weak, spend = (LAB[k] for k in ("R","A","shot","weak","spend"))
words = R["new_words"]
from engine import FIELDS, View, native


def reserve(bank, grants):
    return A["reserve"](bank,grants)


def admit(bank, home, n):
    index = int(bank.credit[home]+bank.debit[home])
    A["advance_reserved"](bank,{home:n},limit=0)
    assert bank.funding_log[home,index][-1]==n
    return [home,index,n]


def basket(cut, u):
    b = reserve(cut,{u:5})
    starts = b.credit+b.debit
    workers = np.array([u],dtype=np.int32)
    view = View(*(getattr(b,field).ctypes.data for field in FIELDS))
    bids = []
    for job in range(3):
        entries = []
        while True:
            reply = native().mounted(ctypes.byref(view),b.a.sink,b.a.bea,b.front.shape[1],
                                     workers.ctypes.data,1)
            if reply==0:
                break
            assert reply==8 and len(entries)<2
            entries.append(admit(b,u,1))
        bids.append(entries)
    return dict(bids=bids,books=words(b,starts))


def experiment(opening, reverse, mesh):
    treated, base, funding = spend(opening,{5:5,12:6},reverse)
    assert funding=={"5":5,"12":6}
    observed = set(base)
    def book(bank, start):
        tape = words(bank,start)
        observed.update(tape)
        return tape
    # All cuts occur along a single originally admitted grant.
    carrier = reserve(treated,{27:1})
    begin = carrier.credit+carrier.debit
    purchase = admit(carrier,27,1)
    selected = {v:k for k,v in F["CUTS"].items()}
    route = F["make"]()["source"]
    stops = {}
    live = {}
    for i in range(1,len(route)):
        u = route[i]
        previous = carrier.credit.copy()
        while carrier.credit[u]==previous[u]:
            assert not carrier.settled
            carrier.advance(limit=1,reverse=reverse)
        assert int((carrier.credit-previous).sum())==1
        if i not in selected:
            continue
        suffix_at = carrier.credit+carrier.debit
        record = dict(prefix=book(carrier,begin),cut=[u,int(carrier.credit[u]),int(carrier.debit[u])],arms={})
        if i==1:
            for n in F["BIDS"]:
                b=reserve(carrier,{u:n})
                ticket=admit(b,u,n)
                b.advance(reverse=reverse)
                live[str(n)] = dict(purchase=ticket,books=book(b,suffix_at))
        for name in ("original","parked","replaced"):
            # A permanent unspent reservation keeps capacity available after an
            # apparatus withdrawal. It is never entered in any funding journal.
            b = reserve(carrier,{u:2})
            replacement = None
            parked = None
            if name!="original":
                assert b.stock[u]>=1
                b.stock[u]-=1
                b.stock[b.a.sink]+=1
                parked = [u,int(suffix_at[u]),1]
                if name=="replaced":
                    replacement=admit(b,u,1)
            assay = basket(b,u)
            observed.update(assay["books"])
            b.advance(reverse=reverse)
            assert b.settled and np.max(b.stock[:b.a.sink])<=1
            suffix=book(b,suffix_at)
            probes={}
            for buyer in F["BUYERS"]:
                test=reserve(b,{buyer:1})
                launch_at=b.credit+b.debit
                launch=admit(test,buyer,1)
                test.advance(reverse=reverse)
                assert test.settled and np.max(test.stock[:test.a.sink])<=1
                probes[str(buyer)] = {"purchase":launch,"books":book(test,launch_at)}
            record["arms"][name]=dict(parked=parked,replacement=replacement,assay=assay,suffix=suffix,probes=probes)
        stops[selected[i]]=record
    carrier.advance(reverse=reverse)
    assert carrier.settled and not carrier.remaining
    original=book(carrier,begin)
    after=carrier.credit+carrier.debit
    price={}
    for n in F["BIDS"]:
        bids={}
        for u in sorted(set(route[1:12])):
            b=reserve(carrier,{u:n})
            entry=admit(b,u,n)
            b.advance(reverse=reverse)
            bids[str(u)]=dict(purchase=entry,books=book(b,after))
        price[str(n)]=bids
    return dict(science=base,funding=funding,input=purchase,source=original,cuts=stops,
                prices=price,live=live,enrolled={v:[mesh.near[int(v)].tolist(),mesh.priority[int(v)].tolist()] for v in observed})


def acquire():
    lab=R["LAB"]["F"]
    panel=lab["calibration"]()[0]["panels"]["97"]
    old=lab["BASE"]["load_file"](R["PURCHASE"]["METER"].parents[1]/"books.json.gz")
    mesh=A["prepare"](202,seed=1477)
    residents=np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        prepared,tape=shot(quiet,5,97,reverse=reverse)
        assert tape==panel["source"]
        base=weak(prepared,panel["trials"][lab["WEAK"]],reverse)
        opening,tape=shot(base,0,1,reverse=reverse)
        assert tape==old["books"]["97"]["flights"]["0"]
        result=experiment(opening,reverse,mesh)
        if reverse:
            assert result==reference
        else:
            reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    archive=HERE/"books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(archive.read_bytes())==raw
    print("Both native orders reproduced all three mobile/rest cuts, source assays, later flights and range purchases.")
