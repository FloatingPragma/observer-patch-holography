"""Run every source purchase, adaptive query and test grant on the same continuing native bank."""
from collections import Counter, defaultdict
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PROFILE = run_path(str(HERE.parent/"acquire.py"))
CURRENTS = run_path(str(HERE.parent/"read.py"))["cut_currents"]
SURVEY = run_path(str(HERE/"survey.py"))
LOADS = run_path(str(HERE/"protocol.py"))["LOADS"]
HOMES, OUTSIDE = tuple(SURVEY["HOMES"]),tuple(PROFILE["EXTERIOR"])
FUNDERS = (*HOMES,35)
A,LAB,shot,weak = (PROFILE[name] for name in ("A","LAB","shot","weak"))
new_words = PROFILE["new_words"]


def spend(bank,grants,reverse,*,pause=False):
    """Admit on the current reserved object. The lookahead capacity never signs a purchase."""
    old = bank.credit+bank.debit
    assert bank.settled
    if grants:
        A["advance_reserved"](bank,grants,reverse=reverse,limit=0 if pause else -1)
    actual = {str(u):bank.funding_log[u,int(old[u])][-1] for u in grants}
    assert actual=={str(u):n for u,n in grants.items()}
    return bank,old,actual


def query(bank,u,roster,reverse):
    before = {v:int(bank.credit[v]) for v in OUTSIDE}
    bank,old,entry=spend(bank,{u:1},reverse,pause=True)
    assert entry=={str(u):1}
    while all(bank.credit[v]==before[v] for v in OUTSIDE):
        assert not bank.settled
        bank.advance(limit=1,reverse=reverse)
    v, = [v for v in OUTSIDE if bank.credit[v]!=before[v]]
    assert int(bank.credit[v])-before[v]==1
    # Only one mobile unit is present. The exterior writes its signed receipt
    # before that station can make a further payment; the full bank remains live.
    mark = bank.words(v)[old[v]:].tobytes()
    assert len(mark)==1 and 3<=mark[0]<6 and roster[v][1][mark[0]-3] in HOMES
    bank.advance(reverse=reverse)
    assert bank.settled
    words=new_words(bank,old)
    assert words[str(v)].startswith(mark.hex())
    return bank,{"donor":u,"first":{str(v):mark.hex()},"books":words}


def survey(bank,roster,reverse):
    options = SURVEY["initial"]()
    assert len(options)==21
    records=[]
    limit=SURVEY["policy"](SURVEY["FULL"])[0]
    while len(options)>1:
        assert len(records)<limit
        u=SURVEY["choose"](options)
        bank,trial=query(bank,u,roster,reverse)
        first,=map(int,trial["first"])
        exterior={str(v):trial["books"].get(str(v),"") for v in OUTSIDE}
        crossing=CURRENTS(exterior,roster)
        back={i:sum(crossing[v,i] for v in OUTSIDE) for i in HOMES}
        options=SURVEY["observe"](options,u,first,back)
        records.append(trial)
    return bank,records


def run(opening,mesh,reverse):
    # One allocation for the whole experiment, before any adaptive choice.
    # Remaining capacity never enters stock until that home is actually paid.
    reserve=Counter()
    for profile in LOADS:
        assert len(profile)==len(FUNDERS) and all(type(n) is int and n>=0 for n in profile)
        reserve.update(dict(zip(FUNDERS,profile,strict=True)))
    bound=SURVEY["policy"](SURVEY["FULL"])[0]
    reserve.update({u:(len(LOADS)+1)*bound for u in HOMES})
    reserve.update(HOMES[j%len(HOMES)] for j in range(len(LOADS)))
    bank=A["reserve"](opening,reserve)
    identity=bank
    start=bank.credit+bank.debit
    public_roster={v:[mesh.near[v].tolist(),mesh.priority[v].tolist()] for v in OUTSIDE}
    bank,initial=survey(bank,public_roster,reverse)
    episodes=[]
    for j,profile in enumerate(LOADS):
        grants={u:n for u,n in zip(FUNDERS,profile,strict=True) if n}
        bank,position,actual=spend(bank,grants,reverse)
        assert bank.settled and bank is identity
        science=new_words(bank,position)
        bank,records=survey(bank,public_roster,reverse)
        bank,test=query(bank,HOMES[j%len(HOMES)],public_roster,reverse)
        episodes.append({"funding":actual,"science":science,"survey":records,"test":test})

    # All published tapes, in their observed append order, must be precisely
    # the full suffix of the original bank after calibration and all episodes.
    admitted=Counter()
    stack=defaultdict(bytearray)
    def append_words(books):
        for v,tape in books.items():
            stack[v].extend(bytes.fromhex(tape))
    def append_query(trial):
        admitted[trial["donor"]]+=1
        append_words(trial["books"])
    for trial in initial:
        append_query(trial)
    for episode in episodes:
        admitted.update({int(u):n for u,n in episode["funding"].items()})
        append_words(episode["science"])
        for trial in episode["survey"]:
            append_query(trial)
        append_query(episode["test"])
    assert bank is identity and bank.settled and bank.remaining==reserve-admitted
    assert {v:t.hex() for v,t in stack.items()}==new_words(bank,start)
    participants=set(map(int,stack))|set(OUTSIDE)|set(HOMES)
    return {"opening_survey":initial,"episodes":episodes,
            "enrolled":{str(v):[mesh.near[v].tolist(),mesh.priority[v].tolist()] for v in participants}}


def acquire():
    calibration=LAB["F"]["calibration"]()[0]["panels"]["97"]
    old=LAB["F"]["BASE"]["load_file"](PROFILE["PURCHASE"]["METER"].parents[1]/"books.json.gz")
    mesh=A["prepare"](202,seed=1477)
    residents=np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    reference=None
    for reverse in (False,True):
        prepared,tape=shot(quiet,5,97,reverse=reverse)
        assert tape==calibration["source"]
        weak_bank=weak(prepared,calibration["trials"][LAB["F"]["WEAK"]],reverse)
        opening,tape=shot(weak_bank,0,1,reverse=reverse)
        assert tape==old["books"]["97"]["flights"]["0"]
        result=run(opening,mesh,reverse)
        if reverse:
            assert result==reference
        else:
            reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    data=acquire()
    raw=json.dumps(data,sort_keys=True,separators=(",",":")).encode()
    path=HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced",len(data["episodes"]),"continuing episodes in both service enumerations.")
