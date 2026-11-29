"""Independent sharp-source and static-transfer checks for the centre-twist study."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.executable_model.carrier import CELL_SEAMS

HERE=Path(__file__).resolve().parent


def on_pair(v,a,b,chi,sign,tags,rotation):
    """Three material stocks and a reference. Rotate and project the selected outgoing tag pair."""
    pair=np.moveaxis(v,(a,b),(0,1))
    charge=np.arange(6)//3
    phase=np.exp(1j*chi*(charge[:,None]-charge[None,:]))
    swapped=pair.swapaxes(0,1)*phase[:,:,None,None]
    result=np.einsum("ij,kl,jlmr->ikmr",rotation,rotation,(pair+sign*swapped)/2,optimize=True)
    result *= (charge==tags[0])[:,None,None,None]*(charge==tags[1])[None,:,None,None]
    return np.moveaxis(result,(0,1),(a,b))


def three_contacts():
    rng=np.random.default_rng(222943)
    v=np.zeros((6,6,6,2),complex)
    v[3:,:3,3:]=rng.normal(size=(3,3,3,2))+1j*rng.normal(size=(3,3,3,2))
    v/=np.linalg.norm(v)
    pairs=[(v,v)]
    worst=0.
    for a,b,edge,chi in ((0,1,(0,1),.231),(1,2,(1,5),2*math.pi/3),(2,0,(5,0),-2*math.pi/3)):
        out=[]
        for left,right in pairs:
            for sign in (1,-1):
                rot=sum(candidate.seam_kraus(edge,0. if sign==1 else math.sqrt(2)))
                for tags in product(range(2),repeat=2):
                    x=on_pair(left,a,b,0.,sign,tags,rot)
                    y=on_pair(right,a,b,chi,sign,tags,rot)
                    overlap=np.vdot(x,y)
                    if abs(overlap)>1e-24:
                        worst=max(worst,float(np.linalg.norm(y-x*overlap/abs(overlap))))
                        out.append((x,y))
                    elif max(np.linalg.norm(x),np.linalg.norm(y))>1e-12:
                        raise ArithmeticError("A twist has a previously absent terminal branch")
        pairs=out
    total=sum(float(np.vdot(x,x).real) for x,y in pairs)
    if abs(total-1)>1e-12 or worst>1e-13:
        raise ArithmeticError("Source-dependent twist phase survived the measured tags")
    return len(pairs),worst,total


def exact_returns(data):
    # A single event is one of 30 physical edges and an unbiased exchange/hold decision.
    states=list(combinations(range(12),2))
    idx={frozenset(s):i for i,s in enumerate(states)}
    edges=list(map(frozenset,CELL_SEAMS))
    n=len(states)
    m=np.zeros((n,n),dtype=object)
    for i,s in enumerate(map(frozenset,states)):
        for e in edges:
            m[i,i]+=1
            dest=idx[s^e] if len(s&e)==1 else i
            m[i,dest]+=1
    checks=0
    for t in (1,4,16):
        direct=np.linalg.matrix_power(m,t)
        for i,s in enumerate(data["pins"]["pin_pairs"]):
            j=idx[frozenset(s)]
            for observer,value in (("return",direct[j,j]),("unbroken_hold",m[j,j]**t)):
                expected=Fraction(value,60**t)
                measured=data["pins"]["magnitudes"][str(t)][observer][i]
                if abs(expected-float(measured))>1e-12:
                    raise ArithmeticError("Endpoint transfer mismatch")
                checks+=1
    return checks


if __name__=="__main__":
    branches,residual,total=three_contacts()
    checks=exact_returns(json.loads((HERE/"results.json").read_bytes()))
    print(f"three-contact nonzero histories {branches}; common-ray residual {residual:.3g}; total {total:.12g}")
    print(f"independent exact return and uninterrupted-hold comparisons {checks}")
