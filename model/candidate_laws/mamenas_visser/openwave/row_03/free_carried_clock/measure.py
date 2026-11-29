"""Acquire independent orbital comparisons on an autonomously transported sharp sphere mark."""
import argparse
from functools import cache
import gzip
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import measure as sphere
from .headline import decode


HERE = Path(__file__).resolve().parent
N = 2**18
TIMES = (0,1,2,4,8,16,32,64,128)
SEEDS = (915021,915029)
NEAR = {p:sorted(other for edge in law.LABELLING if p in edge for other in edge if p!=other)
        for p in range(12)}


@cache
def turn(edge):
    r = law.seam_kraus(edge,math.sqrt(2))[1][3:,3:]
    assert np.max(abs(r.imag)) < 1e-14
    return r.real


def matrices():
    active = np.zeros((108,108))
    positive = active.copy()
    for p,neighbors in NEAR.items():
        for q in neighbors:
            for edge in ((p,q),(q,p)):
                rotation = turn(edge)
                for dest in (p,q):
                    rows,cols = np.s_[9*dest:9*(dest+1)],np.s_[9*p:9*(p+1)]
                    active[rows,cols] += np.kron(rotation,rotation)/20
                    positive[rows,cols] += np.eye(9)/20
    return {"encounter":(positive+active)/2,
            "negative":np.linalg.solve((2*np.eye(108)-positive).T,active.T).T}


def donors():
    archive = json.loads(gzip.decompress((sphere.HERE/"formation.json.gz").read_bytes()))
    rest = sphere.clock.rest
    result = {}
    for level,region in archive["levels"].items():
        for cell in region["cells"]:
            bits=rest.sphere.first_word(cell)
            if sum(bits)!=1:
                continue
            p=bits.index(1)
            matrix,_=rest.material(rest.sphere.steps(cell),p,1,math.sqrt(2))
            result[f"{level}/{cell['cell']}/{p}"]=(p,matrix[:,0].real)
    return result


def hist(rng,weights,n=N):
    w=np.asarray(weights).ravel()
    assert w.min()>-1e-11 and abs(w.sum()-1)<1e-10
    w=w.clip(0)
    return rng.multinomial(n,w/w.sum()).tolist()


def optical(tags, negative):
    a,b=tags
    # Full native SWAP sign first, then two spectrometers on the physically returned stocks.
    if a==b:
        return sphere.probabilities(a,b,1-2*negative,False).reshape(3,3,3)[:2]
    return sphere.probabilities(a,b,0,False).reshape(3,3,3)[:2]


def bank(rng,matrices,v,mode):
    rows=[]
    for rho in matrices:
        weight=np.trace(rho)
        if weight<1e-16:
            rows.append(np.zeros((2,3,3)))
            continue
        negative=np.clip((1-v@rho@v/weight)/2,0,0.5)
        if mode=="parked":
            pair=optical((1,1),negative)
        elif mode=="undo":
            pair=optical((1,1),0.0)
        elif mode=="clear_reference":
            pair=optical((1,0),0.5)
        else:
            raise ValueError(mode)
        rows.append(weight*pair)
    return hist(rng,rows)


def wait_bank(rng,k):
    if not k:
        return [N,0]
    last=4*k+20
    # Number of positive signs preceding the kth negative. Final overflow keeps every start.
    probabilities=[2.0**(-k)]
    for failures in range(last):
        probabilities.append(probabilities[-1]*(k+failures)/(2*(failures+1)))
    probabilities.append(max(0.0,1-math.fsum(probabilities)))
    return hist(rng,probabilities)


def rotating_controls(rng,p,v):
    q=NEAR[p][0]
    r=turn((p,q))
    fixed=np.array([r[2,1]-r[1,2], r[0,2]-r[2,0],r[1,0]-r[0,1]])
    transverse=np.cross(fixed,np.eye(3)[np.argmin(abs(fixed))])
    transverse/=np.linalg.norm(transverse)
    rows={}
    for name,initial in (("donor",v),("transverse",transverse)):
        for k in range(7):
            vector=np.linalg.matrix_power(r,k)@initial
            negative=np.clip((1-(initial@vector)**2)/2,0,0.5)
            # Original-start failures stop at the first positive sign. Position stays/moves
            # can be summed here because the fixed ordered contact always contains the mark.
            probabilities=[2.0**(-j-1) for j in range(k)]
            outgoing=(2.0**(-k)*optical((1,1),negative)).ravel()
            rows[f"{name}/{k}"]=hist(rng,[*probabilities,*outgoing])
    return rows


def trajectory(rng,p,v,index):
    start=p
    tracked=v.copy()
    events=[]
    rotation=np.eye(3)
    active=0
    while active!=8:
        q=NEAR[p][rng.integers(5)]
        orientation,negative,move=map(int,rng.integers(2,size=3))
        edge=(q,p) if orientation else (p,q)
        events.append([q,orientation,negative,move])
        if negative:
            tracked=turn(edge)@tracked
            rotation=turn(edge)@rotation
            active+=1
        if move:
            p=q
    if index%2:
        track_undo=tracked.copy()
        cursor=start
        ordered=[]
        for q,o,neg,move in events:
            if neg:
                ordered.append((q,cursor) if o else (cursor,q))
            cursor=q if move else cursor
        for edge in reversed(ordered):
            track_undo=turn(edge).T@track_undo
        np.testing.assert_allclose(track_undo,v,atol=1e-12)
        probability=0.0
    else:
        probability=np.clip((1-(v@tracked)**2)/2,0,0.5)
    np.testing.assert_allclose(tracked,rotation@v,atol=1e-12)
    terminal=int(np.argmax(hist(rng,optical((1,1),probability),1)))
    return [events,p,terminal]


def acquire():
    transfer=matrices()
    powers={name:{k:np.linalg.matrix_power(t,k) for k in TIMES} for name,t in transfer.items()}
    source=donors()
    reports=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        lab={}
        for key,(p,v) in source.items():
            initial=np.zeros((12,3,3))
            initial[p]=np.outer(v,v)
            curves={}
            for name in transfer:
                for k in TIMES:
                    after=(powers[name][k]@initial.ravel()).reshape(12,3,3)
                    for mode in ("parked","undo","clear_reference"):
                        curves[f"{name}/{k}/{mode}"]=bank(rng,after,v,mode)
            lab[key]={"curves":curves,"waiting":{str(k):wait_bank(rng,k) for k in TIMES},
                      "controls":rotating_controls(rng,p,v),
                      "paths":[trajectory(rng,p,v,i) for i in range(64)]}
        reports.append(lab)
    return {"starts":N,"times":list(TIMES),"seeds":list(SEEDS),"neighbors":NEAR,"labs":reports}


def numerical_modes():
    # Project onto the actually measured real traceless symmetric orbital density.
    bas=[np.diag([1,-1,0])/math.sqrt(2),np.diag([1,1,-2])/math.sqrt(6)]
    for i,j in ((0,1),(0,2),(1,2)):
        a=np.zeros((3,3)); a[i,j]=a[j,i]=1/math.sqrt(2);bas.append(a)
    v=np.kron(np.eye(12),np.array(bas).reshape(5,9).T)
    summary={}
    for name,full in matrices().items():
        t=v.T@full@v
        np.testing.assert_allclose(v@t,full@v,atol=2e-14)
        eigen=np.linalg.eigvals(t)
        summary[name]={"largest_eigenvalue_modulus":float(np.max(abs(eigen))),
                       "largest_singular_value":float(np.linalg.norm(t,2)),
                       "full_spectral_moduli":[round(float(e),11) for e in sorted(abs(eigen),reverse=True)]}
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    data=acquire()
    raw=sphere.encoded(data)
    result=json.dumps(decode(json.loads(raw)),sort_keys=True,indent=2,allow_nan=False)+"\n"
    modes=json.dumps(numerical_modes(),sort_keys=True,indent=2,allow_nan=False)+"\n"
    if args.write:
        (HERE/"counts.json.gz").write_bytes(gzip.compress(raw,mtime=0))
        (HERE/"results.json").write_text(result)
        (HERE/"modes.json").write_text(modes)
    else:
        assert gzip.decompress((HERE/"counts.json.gz").read_bytes())==raw
        assert (HERE/"results.json").read_text()==result
        computed=json.loads(modes)
        saved=json.loads((HERE/"modes.json").read_text())
        for name in saved:
            for item in saved[name]:
                np.testing.assert_allclose(saved[name][item],computed[name][item],atol=2e-11)
        print("Both complete source-conditioned acquisitions reproduced.")


if __name__=="__main__":
    main()
