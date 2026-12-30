"""Acquire blinded source mixtures, first exterior query receipts, and independently funded flights."""
from dataclasses import replace
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PURCHASE = run_path(str(HERE.parents[1] / "displaced_input/acquire.py"))
A, LAB, shot, weak, spend = (PURCHASE[name] for name in ("A","LAB","shot","weak","spend"))
INTERIOR = (5,12,25)
EXTERIOR = (0,14,27,10,42)


def new_words(bank,start):
    touched = np.flatnonzero(bank.credit+bank.debit != start)
    return {str(v):bank.words(int(v))[start[v]:].tobytes().hex() for v in touched}


def first_exterior(parent,buyer,mesh,reverse):
    """One extra unit traces one ticket chain up to its first exterior receiver."""
    bank = A["reserve"](parent,{buyer:1})
    previous = parent.credit+parent.debit
    A["advance_reserved"](bank,{buyer:1},limit=0)
    assert bank.funding_log[buyer,int(previous[buyer])][-1]==1
    while not any(bank.credit[v]!=parent.credit[v] for v in EXTERIOR):
        assert not bank.settled
        bank.advance(limit=1,reverse=reverse)
    prefix = new_words(bank,previous)
    stop, = [v for v in EXTERIOR if bank.credit[v]!=parent.credit[v]]
    assert int(bank.credit[stop]-parent.credit[stop])==1
    assert set(map(int,prefix)) <= set(INTERIOR)|{stop}

    # Match every numbered sender to its actual recipient on the interrupted
    # copy. Only the exterior's one receipt is available to the decoder.
    pages = {int(v):bytes.fromhex(word) for v,word in prefix.items()}
    pos = dict.fromkeys(pages,0)
    u = buyer
    while u!=stop:
        assert u in INTERIOR
        door = pages[u][pos[u]]
        assert door < 3
        pos[u]+=1
        v = int(mesh.near[u,door])
        receipt = pages[v][pos[v]]
        assert 3<=receipt<6 and int(mesh.priority[v,receipt-3])==u
        pos[v]+=1
        u=v
    assert all(pos[v]==len(tape) for v,tape in pages.items())
    assert len(pages[stop])==1
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    whole = new_words(bank,previous)
    assert all(whole[v].startswith(word) for v,word in prefix.items())
    return {str(stop):prefix[str(stop)]},whole


def acquire():
    calibration=LAB["F"]["calibration"]()[0]
    earlier = LAB["F"]["BASE"]["load_file"](PURCHASE["METER"].parents[1]/"books.json.gz")
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    wallets = [{u:n for u,n in zip(INTERIOR,k,strict=True) if n}
               for k in product(range(6),repeat=len(INTERIOR))]
    wallets.append({5:2,12:3,25:4,35:2})
    reference = None
    for reverse in (False,True):
        panel=calibration["panels"]["97"]
        prepared,tape=shot(quiet,5,97,reverse=reverse)
        assert tape==panel["source"]
        base=weak(prepared,panel["trials"][LAB["F"]["WEAK"]],reverse)
        opening,tape=shot(base,0,1,reverse=reverse)
        assert tape==earlier["books"]["97"]["flights"]["0"]
        cases={}
        opening_queries=None
        seen=set()
        for grants in wallets:
            bank,science,funding = spend(opening,grants,reverse) if grants else (opening,{},{})
            seen.update(science)
            queries={}
            for u in INTERIOR:
                prefix,whole=first_exterior(bank,u,mesh,reverse)
                queries[str(u)]=prefix
                seen.update(prefix)
                if u==12:
                    flight=whole
                    seen.update(flight)
            if not grants:
                opening_queries={u:dict(w) for u,w in queries.items()}
            # Opaque trial ID uses the signed trials, independently of the funding ledger.
            payload=json.dumps([science,queries,flight],sort_keys=True,separators=(",",":")).encode()
            key=hashlib.sha256(payload).hexdigest()[:16]
            assert key not in cases
            cases[key]={"funding":funding,"science":science,"queries":queries,"flight":flight}
        assert len(cases)==217
        roster={name:[mesh.near[int(name)].tolist(),mesh.priority[int(name)].tolist()]
                for name in seen}
        assert opening_queries is not None
        result={"opening_queries":opening_queries,"cases":cases,"enrolled":roster}
        if reverse:
            assert result==reference
        else:
            reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes new books.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    out=HERE/"books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(out.read_bytes())==raw
    print("Reproduced all 217 mixtures, 651 signed first exits and 217 full flights in both service orders.")
