"""Two archival controls on the 110-home bounded-202 ball, seed 1500."""
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check import enrolled_cuts, influx, predict


def compare():
    doc=json.loads(gzip.decompress((HERE.parent/"books-202-1500.json.gz").read_bytes()))
    sites={int(h):row for h,row in doc["sites"].items()}
    region=enrolled_cuts(sites,doc["sourcePairs"])[0]["enclosingBall"]
    outside=sites.keys()-region
    arms={}
    for m in (0,1,2,8):
        original=doc["modes"]["location"]["runs"][str(m)]
        b=influx(original,sites,region)
        net=Counter()
        books={}
        for h,encoded in original["words"].items():
            h=int(h)
            if h not in outside:
                continue
            word=bytes.fromhex(encoded)
            books[h]=word
            for event in word:
                op=event%8
                peer=sites[h]["near"][op] if op<3 else sites[h]["priority"][op-3]
                if peer in region:
                    net[h,peer]+=1 if op>=3 else -1
        tx,rx=predict(sites,outside,b)
        arms[m]=b,net,tx,books
    b,net,tx,_=arms[2]
    c,other,ty,_=arms[8]
    assert net==other and sum(b.values())==62 and sum(c.values())==70
    first=min(k for k in tx.keys()|ty.keys() if tx[k]!=ty[k] and sites[k[0]]["near"][k[1]] in outside)
    h,j=first
    print("All signed boundary doors agree on 2/8; exterior issues",h,j,sites[h]["near"][j],tx[first],ty[first])
    b,_,tx,x=arms[0]
    c,_,ty,y=arms[1]
    assert b==c and tx==ty
    h=min(v for v in x.keys()|y.keys() if x.get(v)!=y.get(v))
    first=next(i for i,(u,v) in enumerate(zip(x[h],y[h],strict=True)) if u!=v)
    previous=sites[h]["credit"]+sum(w%8>=3 for w in x[h][:first])
    left,right=x[h][first]%8,y[h][first]%8
    assert min(left,right)>=3
    print("Same gross recipient vector and all terminal door counts on 0/1;",h,"at credit",previous+1,
          "receives",sites[h]["priority"][left-3],"versus",sites[h]["priority"][right-3])


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Checks require assertions")
    compare()
