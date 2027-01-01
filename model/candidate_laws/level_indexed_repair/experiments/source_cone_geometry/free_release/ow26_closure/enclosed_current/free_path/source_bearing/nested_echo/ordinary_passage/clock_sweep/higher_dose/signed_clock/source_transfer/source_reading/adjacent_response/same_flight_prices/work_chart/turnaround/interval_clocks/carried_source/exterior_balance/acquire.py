"""Four exterior funding turns and three native target issues, followed by ordinary free release."""
from collections import Counter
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
L = run_path(str(HERE.parent/"acquire.py"))
A, reserve, admit, words = (L[k] for k in ("A","reserve","admit","words"))


def park(bank, u):
    assert bank.stock[u]>0
    bank.stock[u]-=1
    bank.stock[bank.a.sink]+=1
    return [u,int(bank.credit[u]+bank.debit[u]),1]


def cycle(bank, target, feeder):
    start = bank.credit+bank.debit
    stock = bank.stock.copy()
    hand = bank.hand.copy()
    initial_service = bank.progress.copy()
    view = L["View"](*(getattr(bank,field).ctypes.data for field in L["FIELDS"]))
    custody, purchases = [], []
    def issue(u):
        caller=np.array([u],dtype=np.int32)
        pocket=int(bank.near[u,bank.hand[u]])
        before=int(bank.credit[pocket])
        ret=L["native"]().mounted(ctypes.byref(view),bank.a.sink,bank.a.bea,bank.front.shape[1],
                                   caller.ctypes.data,1)
        if ret==8:
            return None
        assert ret==0 and bank.credit[pocket]==before+1
        return pocket

    jobs=0
    for turns in range(5):
        if turns:
            purchases.append(admit(bank,feeder,3))
            for _ in range(3):
                who=issue(feeder)
                assert who is not None
                if who!=target:
                    custody.append(park(bank,who))
        while jobs<3:
            who=issue(target)
            if who is None:
                break
            custody.append(park(bank,who))
            jobs+=1
    assert jobs==3
    custody.append(park(bank,target))
    assert len(custody)==12 and bank.stock[-1]==stock[-1]+12
    assert np.array_equal(bank.stock[:-1],stock[:-1]) and np.array_equal(bank.hand,hand)
    assert np.array_equal(bank.progress,initial_service)
    return dict(target=target,feeder=feeder,purchases=purchases,custody=custody,books=words(bank,start))


def measure(cut, label, arm, reverse, observe=None, follow=None):
    u,v=F["CUTS"][label]
    refs=F["REFS"]
    # An unused reservation supports ordinary continuation after removal to custody.
    funds=Counter({v:12,u:3,refs[0][1]:24,refs[1][1]:24})
    if arm=="reference-control":
        funds={refs[0][0]:2,refs[0][1]:24,refs[1][1]:24}
    bank=reserve(cut,funds)
    intervention, replacement = None,None
    if arm in ("parked","replaced"):
        intervention=park(bank,u)
        if arm=="replaced":
            replacement=admit(bank,u,1)
    if arm=="reference-control":
        intervention=park(bank,refs[0][0])
    meters=[cycle(bank,*pair) for pair in refs]
    if arm=="reference-control":
        replacement=admit(bank,refs[0][0],1)
    else:
        meters.append(cycle(bank,u,v))
    meters.extend(cycle(bank,*pair) for pair in refs)
    after = bank.credit+bank.debit
    bank.advance(reverse=reverse)
    suffix=words(bank,after)
    if follow is not None:
        follow(bank, label, arm, reverse)
    probes={}
    for owner in (7,52):
        test=reserve(bank,{owner:1})
        start=test.credit+test.debit
        ticket=admit(test,owner,1)
        if observe is not None:
            observe(test, label, arm, owner, reverse)
        test.advance(reverse=reverse)
        assert test.settled
        probes[str(owner)]=dict(purchase=ticket,books=words(test,start))
    return dict(intervention=intervention,replacement=replacement,meters=meters,suffix=suffix,probes=probes)


def collect(observe=None, *, reporter=None, follow=None):
    lab=L["R"]["LAB"]["F"]
    panel=lab["calibration"]()[0]["panels"]["97"]
    old=lab["BASE"]["load_file"](L["R"]["PURCHASE"]["METER"].parents[1]/"books.json.gz")
    previous=json.loads(gzip.decompress((HERE.parent/"books.json.gz").read_bytes()))
    mesh=A["prepare"](202,seed=1477)
    if reporter is not None:
        mesh=replace(mesh, bea=reporter)
    stock=np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=stock,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        base,tape=L["shot"](quiet,5,97,reverse=reverse)
        assert tape==panel["source"]
        prepared=L["weak"](base,panel["trials"][lab["WEAK"]],reverse)
        start,tape=L["shot"](prepared,0,1,reverse=reverse)
        assert tape==old["books"]["97"]["flights"]["0"]
        treated,base,grants=L["spend"](start,{5:5,12:6},reverse)
        assert grants==previous["funding"] and base==previous["science"]
        carrier=reserve(treated,{27:1})
        begin=carrier.credit+carrier.debit
        assert admit(carrier,27,1)==previous["input"]
        cuts,roster={},{}
        for label,(u,v) in F["CUTS"].items():
            target_credit=previous["cuts"][label]["cut"][1]
            while carrier.credit[u]<target_credit:
                assert not carrier.settled
                carrier.advance(limit=1,reverse=reverse)
            assert words(carrier,begin)==previous["cuts"][label]["prefix"]
            arms=(*F["ARMS"],"reference-control") if label=="first12" else F["ARMS"]
            cuts[label]={}
            for arm in arms:
                sample=measure(carrier,label,arm,reverse,observe,follow)
                cuts[label][arm]=sample
                for meter in sample["meters"]:
                    for name in meter["books"]:
                        roster[name]=[mesh.near[int(name)].tolist(),mesh.priority[int(name)].tolist()]
        result=dict(cuts=cuts,roster=roster)
        if reverse:
            assert result==reference
        reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(collect(),sort_keys=True,separators=(",",":")).encode()
    book=HERE/"books.json.gz"
    if sys.argv[1:]:
        with book.open("xb") as stream:
            stream.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(book.read_bytes())==raw
    print("Three source cuts, both exterior reference balances and all free releases agree in both service orders.")
