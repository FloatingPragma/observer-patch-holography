"""Exact centre-disorder tests on native six-slot comparisons and simulated sign counts."""
import argparse
from collections import deque
from itertools import combinations, product
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell, federation
from model.experiments.mamenas_visser_formation.reference import operators

HERE = Path(__file__).resolve().parent
N = 2**18
RADIUS = math.sqrt(math.log(2*8192/.01)/(2*N))
Z = np.exp(2j*np.pi/3)
I = np.eye(36)
SWAP = I[:, [6*j+i for i in range(6) for j in range(6)]]
TAGS = list(product(range(2), repeat=2))
IDX = {s: np.flatnonzero(np.diag(np.kron(law.SECTORS[s[0]], law.SECTORS[s[1]]))) for s in TAGS}


def exchange(k):
    gate = np.kron(law.SECTORS[0] + Z**k*law.SECTORS[1], np.eye(6))
    return gate @ SWAP @ gate.conj().T


def audit():
    boards = [cell(), *(federation(i) for i in range(3))]
    labels = {(p % 12, q % 12) for board in boards for a,b in board.seams for p,q in ((a,b),(b,a))}
    maxerr = moved_error = 0.
    moves = {}
    checks = 0
    for e in sorted(labels):
        for active in (0,1):
            w = sum(operators(*e,active))
            pair = np.kron(w,w)
            for k in range(3):
                change = exchange(k)
                moved = 0.
                for sign in (1,-1):
                    untwisted = pair @ (I+sign*SWAP)/2
                    twisted = pair @ (I+sign*change)/2
                    for s,t in product(TAGS, repeat=2):
                        ij = np.ix_(IDX[t], IDX[s])
                        residual = twisted[ij] - Z**(k*(t[0]-s[0]))*untwisted[ij]
                        maxerr = max(maxerr,float(np.max(abs(residual))))
                        checks += 1
                    moved += np.linalg.norm(twisted[IDX[(0,1)], IDX[(1,0)][0]])**2
                moved_error = max(moved_error,abs(float(moved)-.5))
                if not active:
                    moves[e,k] = float(moved)
    if max(maxerr,moved_error)>4e-13: raise ArithmeticError("resolved exchange premise failed")
    return {"oriented_labels":len(labels),"matrix_blocks":checks,"max_error":maxerr,
            "move_probability_error":moved_error}, moves


def geometry(board):
    coords = law.port_vectors()[0]
    faces = []
    for a,b,c in board.faces():
        normal = np.cross(coords[b]-coords[a],coords[c]-coords[a])
        faces.append((a,b,c) if np.dot(normal,coords[a])>0 else (a,c,b))
    edges = board.seams
    inc = np.zeros((len(faces),len(edges)),int)
    for j,face in enumerate(faces):
        for a,b in zip(face,face[1:]+face[:1],strict=True):
            inc[j,edges.index(tuple(sorted((a,b))))] = 1 if a<b else -1
    assert np.all(inc.sum(axis=0)==0) and np.all(abs(inc).sum(axis=0)==2)
    return edges,faces,inc


def cuts(edges,inc):
    faces = len(inc)
    dual = [sorted((int(g),e) for e in np.flatnonzero(inc[f])
                   for g in np.flatnonzero(inc[:,e]) if g!=f) for f in range(faces)]
    out = []
    for f in range(faces):
        prev = {f:(None,None)}
        visit = deque([f])
        while visit:
            at = visit.popleft()
            for nxt,e in dual[at]:
                if nxt not in prev:
                    prev[nxt]=(at,e)
                    visit.append(nxt)
        for g in range(faces):
            if g==f: continue
            chi = np.zeros(len(edges),int)
            at = g
            path = [at]
            while at!=f:
                prior,e = prev[at]
                chi[e] = inc[prior,e]
                at=prior
                path.append(at)
            v=(f+g)%12
            shifted=chi+np.array([int(b==v)-int(a==v) for a,b in edges])
            want=np.zeros(faces,int);want[f]=1;want[g]=-1
            if any(np.any((inc@k-want)%3) for k in (chi,shifted)):
                raise ArithmeticError("wrong twist endpoints")
            out.append({"faces":[f,g],"dual_path":path[::-1],"base":(chi%3).tolist(),
                        "shifted":(shifted%3).tolist(),"vertex":v})
    return out


def transfer(board, edges, moved, cases):
    states=list(combinations(range(board.n),2))
    mats=np.zeros((len(edges),3,len(states),len(states)))
    for n,e in enumerate(edges):
        a,b=e
        for i,pins in enumerate(states):
            for k in range(3):
                prob=moved[e,k] if (a in pins)!=(b in pins) else 0.
                if prob:
                    change=tuple(sorted((set(pins)^set(e))))
                    mats[n,k,i,states.index(change)]=prob
                mats[n,k,i,i]=1-prob
    ee=np.arange(len(edges))
    base=mats[ee,np.zeros(len(edges),int)].mean(axis=0)
    err=0.
    for case in cases:
        for arm in ("base","shifted"):
            alt=mats[ee,case[arm]].mean(axis=0)
            err=max(err,float(np.max(abs(alt-base))))
    eig=np.linalg.eigvalsh(base)
    if err>1e-13 or eig.min() < -1e-12 or abs(eig[-2])>=1-1e-11:
        raise ArithmeticError("address transfer or mixing changed")
    hits={}
    for t in (1,4,16):
        back=np.linalg.matrix_power(base,t).diagonal()
        hits[str(t)]={"return":back.tolist(),"unbroken_hold":(base.diagonal()**t).tolist()}
    return {"pin_pairs":states,"magnitudes":hits,"eigenvalue_interval":[eig[0],eig[-1]],
            "second_eigenvalue":eig[-2],"unique_stationary_return":1/len(states),
            "max_twist_change":err}


def born_count(rng,p):
    if p < -1e-12 or p>1+1e-12: raise ArithmeticError("invalid probability")
    yes=int(rng.binomial(N,np.clip(p,0,1)))
    if abs(yes/N-p)>RADIUS: raise ArithmeticError("signed band failed")
    return [yes,N-yes]


def receiver(k,phase):
    x=np.eye(36)[:,18]; y=SWAP@x
    v=(x+np.exp(1j*phase)*y)/np.sqrt(2)
    sign=np.vdot(v,exchange(k)@v).real
    return float((1+sign)/2)


def face_clocks(faces):
    out=[]
    reverse=[]
    for a,b in cell().seams:
        w=sum(operators(a,b,1));v=sum(operators(b,a,1))
        reverse.append(float(np.linalg.norm(v@w-np.eye(6),'fro')))
    for f,face in enumerate(faces):
        for orient in (face,face[::-1]):
            for b in (0,1):
                sl=slice(3*b,3*b+3)
                w=np.eye(3)
                for a,c in zip(orient,orient[1:]+orient[:1],strict=True):
                    w=sum(operators(a,c,1))[sl,sl]@w
                err=max(np.max(abs(w.imag)),np.max(abs(w.conj().T@w-np.eye(3))),abs(np.linalg.det(w)-1))
                if err>2e-12:raise ArithmeticError("native colour is not a proper real rotation")
                circ=max(np.linalg.eigvals(w),key=lambda z:z.imag)
                raw=np.trace(w)/3
                out.append({"face":f,"route":orient,"sector":b,"fundamental":[raw.real,raw.imag],
                            "circular_control":[circ.real,circ.imag],"rotation":w.real.tolist(),
                            "distance_to_twists":[float(np.linalg.norm(w-Z**k*np.eye(3),"fro")) for k in (1,2)]})
    return {"routes":out,"raw_reverse_residual_range":[min(reverse),max(reverse)]}


def paired_colours():
    result={}
    for name,c in (("trace",np.eye(3)),("cyclic",np.roll(np.eye(3),1,axis=0))):
        v=np.zeros((6,6));v[3:,3:]=c/np.sqrt(3)
        result[name]=[float(np.vdot(v.ravel(),(I+exchange(k))@v.ravel()/2).real) for k in range(3)]
    return result


def run():
    root=HERE.parents[5]
    if hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()!="6fba0533657fe953015e2158b64c93f3ab584f6bce7851647c00f5ec6754643c":
        raise ValueError("local design changed")
    op,moves=audit()
    board=cell();edges,faces,inc=geometry(board);cases=cuts(edges,inc)
    add=transfer(board,edges,moves,cases);loops=face_clocks(faces);pairs=paired_colours()
    chosen={}
    for c in cases: chosen.setdefault(len(c["dual_path"])-1,c)
    labs=[]
    for seed in (222601,222619):
        rng=np.random.default_rng(seed);tw=[]
        for d,c in sorted(chosen.items()):
            for arm in ("base","shifted"):
                x=[born_count(rng,receiver(k,0)) for k in c[arm]]
                y=[born_count(rng,receiver(k,-np.pi/2)) for k in c[arm]]
                tw.append({"source_faces":c["faces"],"length":d,"cut":arm,"x":x,"y":y})
        lc=[]
        for f in loops["routes"]:
            lc.append({k:[born_count(rng,(1+c)/2) for c in f[k]] for k in ("fundamental","circular_control")})
        pin=[{"stop":int(t),**{k:[born_count(rng,p) for p in arr] for k,arr in panel.items()}}
             for t,panel in add["magnitudes"].items()]
        labs.append({"seed":seed,"cut_tomography":tw,"loop_quadratures":lc,"untwisted_pin_counts":pin,
                     "direct_colour_plus_sign":{k:[born_count(rng,p) for p in l] for k,l in pairs.items()}})
    files=[HERE/"DESIGN.md",Path(__file__),Path(law.__file__),
           root/"model/experiments/mamenas_visser_formation/reference.py",root/"model/executable_model/carrier.py",
           *(root/f"model/executable_model/carriers/FEDERATION_LEVEL{i}.npz" for i in range(3))]
    return {"schema":"mv22-native-centre-twist-v1","inputs":{str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
            "n":N,"bin_radius_99":RADIUS,"operator":op,"edges":edges,"faces":faces,"cuts":cases,
            "pins":add,"colour_signs":pairs,"loops":loops,"labs":labs,"full":False}


def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,(float,np.floating)):return round(float(x),12) or 0.
    if isinstance(x,np.integer):return int(x)
    return x


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    args=p.parse_args();dst=HERE/"results.json"
    s=json.dumps(clean(run()),separators=(",",":"),allow_nan=False)+"\n"
    if args.write:dst.write_text(s)
    elif dst.read_text()!=s:raise ValueError("twist receipt changed")
    else:print("Reproduced all centre twists, signed loops and pin-return counts.")
