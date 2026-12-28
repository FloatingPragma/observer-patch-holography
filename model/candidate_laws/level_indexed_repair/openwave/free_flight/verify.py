"""Check each cut against a local receipt, including moving stock, from saved endpoint records."""

import argparse
from collections import Counter
import gzip
import json
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
N, MOD = 38, 6480


def calibration():
    sample = json.loads((HERE.parent / "charge/results.json").read_bytes())
    near = np.asarray(sample["runs"][0]["apparatus"]["near"])
    lap = 3 * np.eye(N, dtype=int)
    for u, row in enumerate(near):
        for v in row:
            if v < N:
                lap[u,v] -= 1
    positions = np.zeros((int(near.max()) + 1, N), dtype=int)
    positions[:N] = np.rint(MOD * np.linalg.inv(lap)).astype(int)
    # No floating point result enters the proof until this exact equality holds.
    assert np.array_equal(lap @ positions[:N], MOD * np.eye(N, dtype=int))
    jumps = positions[:N,None,:] - positions[near]
    scores = np.zeros_like(jumps)
    scores[:,1] = jumps[:,0]
    scores[:,2] = jumps[:,0] + jumps[:,1]
    assert np.all(jumps.sum(axis=1) % MOD == 0)
    return scores, near, positions


def sector(sides, scores):
    return scores[np.arange(N),(sides+1)%3].sum(axis=0)


def histories(path, end, near, scores):
    arrows=np.array(end)
    for r in reversed(path):
        _,u,_,_,side,*_=r
        assert arrows[u]==side
        arrows[u]=(side-1)%3
    stock=path[0][1]
    ledger=sector(arrows,scores)
    start=(arrows.copy(), stock, ledger)
    visits={u:[] for u in (0,11)}
    checks=[]
    for r in path:
        _,u,_,_,side,v,entry,clock,_=r
        assert stock==u and near[u,side]==v
        old=(arrows[u]+1)%3
        assert side==old
        arrows[u]=side
        ledger=ledger+scores[u,(side+1)%3]-scores[u,old]
        stock=v
        if v in visits:
            assert not visits[v] or visits[v][-1]["clock"]+1==clock
            visits[v].append(dict(entry=entry,clock=clock,arrows=arrows.copy()))
        checks.append((ledger.copy(), stock))
    assert arrows.tolist()==end
    return start,checks,visits


def run():
    scores,near,X=calibration()
    saved=json.loads((HERE/"results.json").read_bytes())
    receipts=json.loads(gzip.decompress((HERE/"flight-books.json.gz").read_bytes()))
    sink=int(near.max())
    all_pairs={}
    for u in [*range(N),sink]:
        for v in [*range(N),sink]:
            if u==v:
                continue
            c=tuple((X[u]-X[v])%MOD)
            assert any(c) and c not in all_pairs
            all_pairs[c]=(u,v)
    result=[]
    for case in saved["cases"]:
        label=f'{case["seed"]}-'+("registered" if case["sources"]==saved["cases"][0]["sources"] else "selected")
        pair=tuple(case["sources"])
        target=(X[pair[0]]-X[pair[1]])%MOD
        for shot,(r,paths) in enumerate(zip(case["steps"],receipts[label],strict=True)):
            a,b=[histories(path,arrows,near,scores) for path,arrows in zip(paths,r["lastSides"],strict=True)]
            for opening,states,_ in (a,b):
                _,u,L=opening
                assert all(np.array_equal((C+X[v])%MOD,(L+X[u])%MOD) for C,v in states)
            assert np.array_equal((a[0][2]+X[a[0][1]]-b[0][2]-X[b[0][1]])%MOD,target)
            matching=[]
            for listener in (0,11):
                for kth,(left,right) in enumerate(zip(a[2][listener],b[2][listener]),1):
                    la,ra=left["arrows"],right["arrows"]
                    delta=tuple((sector(la,scores)-sector(ra,scores))%MOD)
                    assert all_pairs[delta]==pair
                    support=np.flatnonzero(la!=ra).tolist()
                    assert len(support)>1 or support[0] in pair
                    matching.append(dict(reader=listener,receiptFromRelease=kth,
                                         entries=[left["entry"],right["entry"]],credits=[left["clock"],right["clock"]],
                                         support=support))
            result.append(dict(case=label,shot=shot,grant=r["deposits"],marks=matching,
                               nativeLegs=list(map(len,paths))))
    return dict(distinctOrderedPositionPairs=len(all_pairs), flights=result)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    r=run()
    text=json.dumps(r,separators=(",",":"))+"\n"
    if args.write:
        (HERE/"in-flight.json").write_text(text)
    else:
        assert (HERE/"in-flight.json").read_text()==text
    rows=r["flights"]
    print(len(rows),sum(sum(f["nativeLegs"]) for f in rows),
          sum(len(f["marks"]) for f in rows),Counter(m["reader"] for f in rows for m in f["marks"]))
