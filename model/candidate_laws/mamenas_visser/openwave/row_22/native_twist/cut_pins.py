"""Rebuild the twisted two-marker transfer on each enrolled cut with fresh count streams."""
import argparse
from collections import deque
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate

HERE=Path(__file__).resolve().parent
N=2**18
EPS=math.sqrt(math.log(2*512/.01)/(2*N))


def one_edge(edge,k):
    # Real material at both addresses, with the marker coloured along a complex ray.
    # Matrix ordering is (left colour,right colour), with sectors read after the service.
    mark=np.array([0,0,0,1,1j,-.2]);mark/=np.linalg.norm(mark)
    blank=np.array([1.,-.1,.4,0,0,0]);blank/=np.linalg.norm(blank)
    F=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    z=np.exp(2j*np.pi*k/3)
    gate=np.diag(np.repeat([1,1,1,z,z,z],6))
    F=gate@F@gate.conj().T
    ans=[]
    for first in (True,False):
        x=np.kron(mark,blank) if first else np.kron(blank,mark)
        p=0.
        for sign in (1,-1):
            branch=(x+sign*F@x)/2
            mat=sum(candidate.seam_kraus(edge,0 if sign==1 else math.sqrt(2)))
            after=(np.kron(mat,mat)@branch).reshape(6,6)
            moved=after[:3,3:] if first else after[3:,:3]
            p+=np.vdot(moved,moved).real
        ans.append(p)
    return ans


def run():
    from itertools import combinations
    main=HERE/"results.json"
    assert sha256(main.read_bytes()).hexdigest()=="475b2d6498b14a91fe6cecef94ddec30b5ff6bcd8617460a23fa1192b7390d16"
    note=HERE/"COUNT_ADDENDUM.md"
    assert sha256(note.read_bytes()).hexdigest()=="dc09621e233cec43c53a791d16b691e8d7cce6a54398dbdf2c8f5ec10b019c56"
    original=json.loads(main.read_bytes());edges=list(map(tuple,original["edges"]))
    states=list(combinations(range(12),2));distance={0:0};todo=deque([0])
    while todo:
        a=todo.popleft()
        for e in edges:
            if a in e:
                b=sum(e)-a
                if b not in distance:distance[b]=distance[a]+1;todo.append(b)
    pins=[(0,min(b for b in distance if distance[b]==j)) for j in range(1,max(distance.values())+1)]
    moves={(e,k):one_edge(e,k) for e in edges for k in range(3)}
    chosen={}
    for c in original["cuts"]:chosen.setdefault(len(c["dual_path"])-1,c)
    settings=[("0",[-1,-1],"reference", [0]*len(edges))]
    settings.extend((str(d),c["faces"],arm,c[arm]) for d,c in chosen.items() for arm in ("base","shifted"))
    labs=[]
    for seed in (222701,222719):
        rng=np.random.default_rng(seed);runs=[]
        for d,faces,arm,chi in settings:
            m=np.zeros((66,66))
            for e,k in zip(edges,chi,strict=True):
                for i,s in enumerate(states):
                    if (e[0] in s)!=(e[1] in s):
                        p=moves[e,k][0 if e[0] in s else 1]
                        j=states.index(tuple(sorted(set(s)^set(e))))
                        m[i,j]+=p/30
                    else:p=0.
                    m[i,i]+=(1-p)/30
            panel=[]
            for t in (1,4,16):
                mat=np.linalg.matrix_power(m,t)
                for pair in pins:
                    i=states.index(pair); p=[mat[i,i],m[i,i]**t];counts=[]
                    for b in p:
                        yes=int(rng.binomial(N,b));
                        if abs(yes/N-b)>EPS:raise ArithmeticError("additional cut count failed")
                        counts.append([yes,N-yes])
                    panel.append({"stop":t,"pins":pair,"return_hold":list(map(float,p)),"plus_no":counts})
            runs.append({"dual_length":d,"dual_faces":faces,"cut":arm,"records":panel})
        labs.append({"seed":seed,"runs":runs})
    return {"schema":"native-twist-pinned-counts-v1","starts":N,"radius_99":EPS,"labs":labs,
            "inputs":{p.name:sha256(p.read_bytes()).hexdigest() for p in (note,Path(__file__),main)}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--write",action="store_true");args=p.parse_args()
    text=json.dumps(run(),separators=(",",":"),allow_nan=False)+"\n";dst=HERE/"cut_pins.json"
    if args.write:dst.write_text(text)
    elif text!=dst.read_text():raise ValueError("changed cut-pins receipt")
    else:print("Reproduced independent twisted pin cohorts.")
