"""Detect settled occupancy after two freely released pulses meet at adjacent vacancies."""
import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import Settlement, distances, front_opening, peers
from continuation import reserve,advance_reserved

C,D,X,R = 2035,2044,2047,2021
RAYS = ((1992,2033,2038,C),(1936,1943,1940,C))
SOURCES = [p[0] for p in RAYS]
PLANS = {"blank":[], "A":[[0]], "B":[[1]], "pair":[[0,1]],
         "A-B":[[0],[1]],"B-A":[[1],[0]]}


def prepare(radius,marks):
    mesh,loc=front_opening(radius)
    stock=np.zeros_like(mesh.stock)
    hand=np.zeros_like(mesh.hand)
    mask=np.zeros_like(mesh.mask)
    for i,path in enumerate(RAYS):
        mask[loc(path[0])]=marks[i]
        for u,v in zip(path,path[1:]):
            stock[loc(u)]=1
            hand[loc(u)]=peers(u).index(v)
    stock[loc(R)]=1
    mask[loc(R)]=1
    for u,v in ((R,D),(C,D),(D,X)):
        hand[loc(u)]=peers(u).index(v)
    return replace(mesh,stock=stock,hand=hand,mask=mask),loc


def snapshot(bank,loc,radius):
    # Any payer outside the true collar would invalidate the full-sphere prefix.
    active=np.flatnonzero(bank.credit+bank.debit)
    result={}
    collar=distances(radius)
    for i in map(int,active):
        u=2*bank.a.names[i//2]+i%2
        assert u//2 in collar and collar[u//2] < radius-1
        assert [loc(v) for v in peers(u)]==list(bank.near[i])
        book=bank.words(i).tobytes().hex()
        result[u]=book
    return result


def acquire(radius,marks,preload,plan):
    mesh,loc=prepare(radius,marks)
    funded=[loc(R)] if preload else []
    for packet in PLANS[plan]:
        funded.extend(loc(SOURCES[i]) for i in packet)
    bank=reserve(Settlement(mesh).advance(),funded)
    if preload:
        advance_reserved(bank,[loc(R)])
    for packet in PLANS[plan]:
        advance_reserved(bank,[loc(SOURCES[i]) for i in packet])
    assert bank.settled
    stored=snapshot(bank,loc,radius)
    probes={}
    for home,marker in ((C,1940),(D,R)):
        g=reserve(bank,{loc(home):1,loc(marker):4})
        # Give the local test unit one full opportunity before the marked
        # reply is launched. Both possible final readings are positive events.
        advance_reserved(g,[loc(home)],limit=2)
        g.mask[loc(marker)] |= 16
        advance_reserved(g,{loc(marker):4})
        assert g.settled
        probes[home]=snapshot(g,loc,radius)
    return dict(stored=stored,probes=probes)


def decode(books):
    events,issued,received={},{},{}
    for key,hexword in books.items():
        u=int(key)
        counts=[0]*6
        credit=0
        rows=[]
        for entry,w in enumerate(bytes.fromhex(hexword),1):
            op=w%8
            counts[op]+=1
            if op>=3:
                credit+=1
                v=sorted(peers(u))[op-3]
                ticket=(v,peers(v).index(u),counts[op])
                table=received
            else:
                v=peers(u)[op]
                ticket=(u,op,counts[op])
                table=issued
            row=dict(home=u,peer=v,incoming=op>=3,entry=entry,credit=credit,ticket=ticket,tag=w//8)
            assert ticket not in table
            table[ticket]=row
            rows.append(row)
        events[u]=rows
    assert set(issued)==set(received)
    for t,s in issued.items():
        r=received[t]
        assert (s["home"],s["peer"],s["tag"])==(r["peer"],r["home"],r["tag"])
    return events,issued,received


def analyze(case,marks,preload,plan):
    events,issued,received=decode(case["stored"])
    paths=[i for packet in PLANS[plan] for i in packet]
    for i in paths:
        for u,v in zip(RAYS[i],RAYS[i][1:]):
            ticket=(u,peers(u).index(v),1)
            assert issued[ticket]["tag"]==received[ticket]["tag"]==marks[i]
    c=events.get(C,[])
    d=events.get(D,[])
    x=events.get(X,[])
    cin=[r for r in c if r["incoming"]]
    cout=[s for s in c if not s["incoming"]]
    assert sorted(r["peer"] for r in cin)==sorted(RAYS[i][-2] for i in paths)
    joined=marks[0]|marks[1]
    assert [s["peer"] for s in cout]==([D] if len(paths)==2 else [])
    if cout:
        assert cout[0]["tag"]==joined
        assert all(r["entry"]<cout[0]["entry"] for r in cin)
    din=[r for r in d if r["incoming"]]
    assert [r["peer"] for r in din]==([R] if preload else [])+([C] if cout else [])
    assert [r["tag"] for r in din]==([1] if preload else [])+([joined] if cout else [])
    assert len(x)==int(bool(preload and cout))
    if x:
        assert (x[0]["peer"],x[0]["tag"])==(D,1|joined)
    inventory={}
    for dot,marker in ((C,1940),(D,R)):
        rows,probe_issues,probe_receipts=decode(case["probes"][str(dot)])
        already=len(events.get(dot,[]))
        assert rows[dot][:already]==events.get(dot,[])
        extra=rows[dot][already:]
        paid=next(s for s in extra if not s["incoming"])
        reply=next(r for r in extra if r["incoming"] and r["peer"]==marker and r["tag"]&16)
        assert paid["ticket"] in probe_receipts and reply["ticket"] in probe_issues
        filled=paid["entry"]<reply["entry"]
        assert filled==(bool(paths) if dot==C else bool(preload or len(paths)==2))
        inventory[dot]=dict(filled=filled,payoutEntry=paid["entry"],payoutCredit=paid["credit"],
                            payoutTicket=paid["ticket"],replyEntry=reply["entry"],replyCredit=reply["credit"],
                            replyTicket=reply["ticket"])
    return dict(arrivalTagsC=[r["tag"] for r in cin],arrivalTagsD=[r["tag"] for r in din],
                outgoingAtC=[[s["credit"],s["peer"],s["tag"]] for s in cout],
                outletTags=[r["tag"] for r in x],inventory=inventory)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire",action="store_true")
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    archive=HERE/"books.json.gz"
    if args.acquire:
        data={}
        for a in (1,2):
            for b in (1,2):
                for preload in (0,1):
                    for plan in PLANS:
                        row=acquire(16,(a,b),preload,plan)
                        assert row==acquire(17,(a,b),preload,plan)
                        data[f"{a}{b}/{preload}/{plan}"]=row
        packed=json.dumps(data,separators=(",",":")).encode()
        if args.write:
            archive.write_bytes(gzip.compress(packed,mtime=0))
        else:
            assert gzip.decompress(archive.read_bytes())==packed
    data=json.loads(gzip.decompress(archive.read_bytes()))
    result={}
    for key,row in data.items():
        tags,pre,plan=key.split("/")
        result[key]=analyze(row,tuple(map(int,tags)),int(pre),plan)
    result["archiveSHA256"]=sha256(archive.read_bytes()).hexdigest()
    payload=json.dumps(result,indent=2)+"\n"
    path=HERE/"readings.json"
    if args.write:
        path.write_text(payload)
    else:
        assert payload==path.read_text()
    print(len(data),"release preparations with two independently read inventories")
