"""Select a held exterior release from the predicted door tables, then pay a new probe."""
import argparse
from collections import deque
import gzip
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check import enrolled_cuts, influx, predict
from acquire import Settlement, prepare, grants, release_probe, settle


def forecast(data, name, masks):
    sites={int(h):d for h,d in data["sites"].items()}
    cuts,_=enrolled_cuts(sites,data["sourcePairs"])
    inside=cuts[name]
    outside=sites.keys()-inside
    distances=dict.fromkeys(inside,0)
    queue=deque(sorted(inside))
    while queue:
        h=queue.popleft()
        for v in sites[h]["near"]:
            if v in sites and v not in distances:
                distances[v]=1+distances[h]
                queue.append(v)
    arms=[]
    for m in masks:
        book=data["modes"]["location"]["runs"][str(m)]
        gross=influx(book,sites,inside)
        tx,rx=predict(sites,outside,gross)
        arms.append((sum(gross.values()),tx,rx))
    assert arms[0][0] == arms[1][0]
    candidates=[]
    for h in outside:
        readings=[]
        for _,tx,rx in arms:
            side=(sites[h]["hand"]+sum(tx[h,k] for k in range(3)))%3
            v=sites[h]["near"][side]
            if v not in outside:
                break
            readings.append([h,sites[h]["credit"]+rx[h],side,sites[h]["sent"][side]+tx[h,side]+1,
                             v,sites[v]["credit"]+rx[v]+1])
        if len(readings)==2 and readings[0][4]!=readings[1][4]:
            candidates.append((distances[h],-h,readings))
    if not candidates:
        return {"responders":0,"gross":arms[0][0]}
    distance,_,readings=max(candidates)
    return {"responders":len(candidates),"gross":arms[0][0],"distanceInContacts":distance,
            "readings":readings}


def test(seed,cut,masks):
    filename=HERE.parent/f"books-202-{seed}.json.gz"
    data=json.loads(gzip.decompress(filename.read_bytes()))
    prediction=forecast(data,cut,masks)
    if not prediction["responders"]:
        return {"cut":cut,"masks":masks,"prediction":prediction}
    root=Settlement(prepare(202,seed=seed,stock=4,reverse_priority=True)).advance()
    h=prediction["readings"][0][0]
    measured=[]
    for m,expected in zip(masks,prediction["readings"],strict=True):
        after=settle(root,grants(m,data["sourcePairs"],"location"))
        result=release_probe(after,h)
        got=[h,result["credit"],result["side"],result["ordinal"],result["payee"],result["receipt"][1]]
        assert got==expected
        measured.append(result)
    return {"cut":cut,"masks":masks,"prediction":prediction,"measured":measured}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    opt=parser.parse_args()
    if not __debug__: parser.error("Checks require assertions")
    output={"1499":test(1499,"connected",[4,12]),"1500":test(1500,"enclosingBall",[0,8])}
    p=HERE/"probes.json"
    if opt.record: p.write_text(json.dumps(output,indent=2,sort_keys=True)+"\n")
    else: assert json.loads(p.read_bytes())==output
    for seed,experiment in output.items(): print(seed,experiment["prediction"])
