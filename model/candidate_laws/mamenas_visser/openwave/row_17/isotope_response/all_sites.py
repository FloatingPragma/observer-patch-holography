"""Exhaustive two- and three-cell spatial/sector assignment extrema."""
from functools import cache
from itertools import combinations, product

import numpy as np
from scipy.spatial.transform import Rotation

from .instrument import (EDGES, IDENTITY, READ_SHOTS, STATIONS, bank_counts, native,
                         num, rng, transfer_read)
from .survey import CHANNELS

PORTS=tuple(range(12))
INCIDENT=tuple(tuple(e for e in EDGES if i in e) for i in PORTS)


@cache
def local(site,values,rev,commutator):
    matrix=np.tile(IDENTITY,(2,1,1))
    pairs=list(zip(INCIDENT[site],values[1:],strict=True))
    for e,neighbour in reversed(pairs) if rev else pairs:
        s=abs(values[0]-neighbour)*np.sqrt(2/3)
        matrix=np.asarray(native(e,s,commutator)) @ matrix
    return Rotation.from_matrix(matrix).magnitude()


def profile(xs,rev,commutator=True):
    return np.array([local(i,tuple([xs[i]]+[xs[b if a==i else a] for a,b in INCIDENT[i]]),
                            rev,commutator) for i in PORTS])


@cache
def one(z,n,pbit,rev,commutator):
    blanks=12-z-n
    best=np.full(blanks+1,-np.inf)
    where=[None]*(blanks+1)
    cases=0
    for ps in combinations(PORTS,z):
        for ns in combinations([s for s in PORTS if s not in ps],n):
            xs=[.5]*12
            for i in ps: xs[i]=pbit
            for i in ns: xs[i]=1-pbit
            phase=profile(xs,rev,commutator)
            vac=[i for i in PORTS if xs[i]==.5]
            base=sum(phase[i,0 if xs[i]==.5 else int(xs[i])] for i in PORTS)
            gains=sorted(((phase[i,1]-phase[i,0],i) for i in vac),reverse=True)
            row=base+np.cumsum([0]+[x[0] for x in gains])
            for k in np.flatnonzero(row>best+1e-13):
                where[k]=(ps,ns,tuple(i for _,i in gains[:k]))
                best[k]=row[k]
            cases+=1
    return tuple(best),tuple(where),cases


def combine(groups,pbit,rev,commutator):
    tables=[one(*g,pbit,rev,commutator) for g in groups]
    nblank=sum(len(t[0])-1 for t in tables)
    best=(-np.inf,None)
    for split in product(*(range(len(t[0])) for t in tables)):
        if sum(split) not in {nblank//2,(nblank+1)//2}:
            continue
        score=sum(t[0][k] for t,k in zip(tables,split,strict=True))
        if score>best[0]+1e-13:
            best=(score,[t[1][k] for t,k in zip(tables,split,strict=True)])
    return {"maximum":num(best[0]),"witness_P_N_second_blanks":[[list(x) for x in r] for r in best[1]],
            "placement_counts":[t[2] for t in tables]}


def exhaustive(commutator=True):
    report={}
    for name,(parent,parts) in CHANNELS.items():
        data={}
        for pbit,rev in product((0,1),(False,True)):
            join=combine((parent,)+((0,0),)*(len(parts)-1),pbit,rev,commutator)
            split=combine(parts,pbit,rev,commutator)
            data[f"P{pbit}/{'descending' if rev else 'ascending'}"]={
                "joined":join,"separated":split,"connected":num(join["maximum"]-split["maximum"])}
        report[name]=data
    return report


def verify_witnesses(apparatus,report):
    out={}
    for channel,rows in report.items():
        out[channel]={}
        for condition,row in rows.items():
            pbit=int(condition[1]); reverse=condition.endswith("descending")
            arms={}
            for arm in ("joined","separated"):
                rec={}
                fractions,primary=[],[]
                for ps,ns,second in row[arm]["witness_P_N_second_blanks"]:
                    f=[.5]*12; word=[0]*12
                    for i in ps: f[i]=word[i]=pbit
                    for i in ns: f[i]=word[i]=1-pbit
                    for i in second: word[i]=1
                    fractions.append(f); primary+=word
                partner=[1-b if x==.5 else b for x,b in zip(sum(fractions,[]),primary,strict=True)]
                for station in STATIONS:
                    key=(channel,condition,arm,station,"all sites")
                    transfers=np.concatenate([apparatus.cycle(f,station,"cell",i,reverse)
                                              for i,f in enumerate(fractions)])
                    theta,z=transfer_read(transfers,primary)
                    _,other=transfer_read(transfers,partner)
                    cal=rng("held local periods",*key)
                    # On independent launches use the same two-word, three-key
                    # preparation. Store all settings and both detector outputs.
                    # For the selected word each local read averages keys 0 and
                    # 1, which give the same fundamental (P=1/2 * 2/3).
                    clocks=[]
                    for t in theta:
                        xyz=[]
                        for prob in ((1+np.cos(t))/2,(1+np.sin(t))/2):
                            n=int(cal.binomial(READ_SHOTS,1/3))
                            plus=int(cal.binomial(n,np.clip(prob,0,1)))
                            xyz.append([plus,n-plus,READ_SHOTS-n])
                        clocks.append(xyz)
                    rec[station]={"posted_width":num(sum(theta)),
                                  "one_site_XY_plus_minus_other":clocks,
                                  "ramsey":bank_counts(key,{"witness":z,"complement":other},(1,4))}
                arms[arm]=rec
            out[channel][condition]=arms
    return out
