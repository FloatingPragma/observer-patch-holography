"""Score the single-reader exterior meters and verify every purchase, withdrawal and later ordinary ticket."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
F=run_path(str(HERE/"forecast.py"))
B=run_path(str(HERE.parent/"read.py"))


def archived(file):
    return json.loads(gzip.decompress(file.read_bytes()))


def check_meter(meter, expected, current_units, versions, roster, sink):
    target,feeder=expected["target"],expected["feeder"]
    assert [meter[k] for k in ("target","feeder")]==[target,feeder]

    # Read the price from one exterior journal before reconstructing the target.
    observed=bytes.fromhex(meter["books"][str(feeder)])
    receipts=[j for j,v in enumerate(observed) if v>=3]
    arrival,=receipts
    assert len(observed)==13 and arrival%3==0
    assert observed[arrival]==3+roster[feeder][1].index(target)
    price=arrival//3

    words=defaultdict(bytearray)
    purchases, custody=[],[]
    end=Counter()
    def issue(home, payee):
        words[str(home)].append(roster[home][0].index(payee))
        words[str(payee)].append(3+roster[payee][1].index(home))
        versions[home]+=1
        versions[payee]+=1
        end[home]-=1
        end[payee]+=1

    def collect(home):
        custody.append([home,versions[home],1])
        end[home]-=1

    done=0
    for turn in range(5):
        if turn:
            purchases.append([feeder,versions[feeder],3])
            end[feeder]+=3
            for payee in expected["turn"]:
                issue(feeder,payee)
                if payee!=target:
                    collect(payee)
        while done<3 and current_units+end[target]>=2:
            payee=expected["issues"][done]
            issue(target,payee)
            collect(payee)
            done+=1
    assert current_units+end[target]>=1 and done==3
    collect(target)
    assert not any(end.values()) and len(custody)==12
    assert meter["purchases"]==purchases and meter["custody"]==custody
    assert meter["books"]=={k:bytes(v).hex() for k,v in words.items()}
    edges,issues=B["TICKETS"](meter["books"],roster,sink)
    assert (sum(edges.values()),issues)==(15,Counter({feeder:12,target:3}))
    assert price==4-current_units
    return price


def read():
    previous=archived(HERE.parent/"books.json.gz")
    actual=archived(HERE/"books.json.gz")
    forecast=json.loads((HERE/"forecast.json").read_text())
    assert forecast==F["make"]()
    _,_,roster,sink,_=B["F"]["F"]["PRIOR"]["input_opening"]()
    for extra in (previous["enrolled"],actual["roster"]):
        B["R"]["register"](roster,extra)
    price=B["P"]["D"]["PRICE"]
    source,_,_,_,first,_=price["P"]["inputs"]()
    panel=source["panels"]["97"]
    opening=(panel["source"],panel["trials"][price["F"]["WEAK"]]["books"],first["books"]["97"]["flights"]["0"],
             previous["science"])
    cycles,probes=0,0
    for label,(u,v) in F["CUTS"].items():
        old=previous["cuts"][label]
        opening_at_cut=(*opening,old["prefix"])
        footprint=[]
        for target,feeder in ((u,v),*F["REFS"]):
            footprint.append(set(roster[target][0]+roster[feeder][0]+[target,feeder]))
        assert all(not (left & right) for i,left in enumerate(footprint) for right in footprint[i+1:])
        arms=(*F["ARMS"],"reference-control") if label=="first12" else F["ARMS"]
        assert set(actual["cuts"][label])==set(arms)
        for arm in arms:
            sample=actual["cuts"][label][arm]
            control=arm=="reference-control"
            baseline=old["arms"]["original" if control else arm]
            meters=sample["meters"]
            touched={int(k) for meter in meters for k in meter["books"]}|{u,89,7,52}
            versions={h:len(B["local"](opening_at_cut,h)) for h in touched}
            withdrawn=89 if control else u
            parked=[withdrawn,versions[withdrawn],1] if control or arm in ("parked","replaced") else None
            assert sample["intervention"]==parked
            if not control:
                assert sample["replacement"]==(parked if arm=="replaced" else None)
            expected_sites=([89,143,89,143] if control else [89,143,u,89,143])
            readings=[]
            for i,(meter,site) in enumerate(zip(meters,expected_sites,strict=True)):
                if control and i==2:
                    assert sample["replacement"]==[89,versions[89],1]
                exp=forecast[label][str(site)]
                missing=(control and site==89 and i==0) or (arm=="parked" and site==u)
                readings.append(check_meter(meter,exp,exp["starting_units"]-int(missing),versions,roster,sink))
                cycles+=1
            assert sample["suffix"]==baseline["suffix"]
            for owner,trial in sample["probes"].items():
                h=int(owner)
                versions[h]+=len(bytes.fromhex(sample["suffix"].get(owner,"")))
                assert trial["purchase"]==[h,versions[h],1]
                assert trial["books"]==baseline["probes"][owner]["books"]
                B["ROUTE"](h,trial["books"],roster,sink)
                probes+=1
            print(label,arm,readings)
    assert (cycles,probes)==(49,20)
    print("49 closed meters and 20 subsequent full probe books passed, including the reference withdrawal control.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
