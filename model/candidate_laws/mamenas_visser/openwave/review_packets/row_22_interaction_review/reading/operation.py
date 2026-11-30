"""Stationary bulk colour comparisons with two fixed external reload addresses."""
from fractions import Fraction
from itertools import combinations
from math import log, sqrt

import numpy as np

from model.executable_model import carrier

SEEDS=(431221,431251)
SHOTS=2**26
STOPS=(0,1,16,128,512,2048,4096)
STANDARDS={'trace':(1.,1.),'cyclic':(0.,0.),'dephased_trace':(1.,1/3),
           'dephased_cyclic':(0.,0.),'independent':(1/3,1/9)}
PAIRS=list(combinations(range(12),2))
INDEX={p:i for i,p in enumerate(PAIRS)}
EDGES=sorted(tuple(sorted(e)) for e in carrier.cell().seams)
FACES=[p for p in combinations(range(12),3) if all(e in EDGES for e in combinations(p,2))]


def perm(a, edge):
    x,y=edge
    return y if a==x else x if a==y else a


def swap(pair,edge):
    return tuple(sorted(perm(i,edge) for i in pair))


def exact_solve(matrix,source):
    """Fraction-free symmetric positive-definite grounded graph solve."""
    n=len(source)
    rows=[list(a)+[b] for a,b in zip(matrix,source)]
    previous=1
    for col in range(n-1):
        pivot=rows[col][col]
        assert pivot>0
        for i in range(col+1,n):
            scale=rows[i][col]
            for j in range(col+1,n+1):
                num=pivot*rows[i][j]-scale*rows[col][j]
                q,r=divmod(num,previous)
                assert r==0
                rows[i][j]=q
        previous=pivot
    result=[Fraction(0)]*n
    for i in reversed(range(n)):
        result[i]=(rows[i][-1]-sum(rows[i][j]*result[j] for j in range(i+1,n)))/Fraction(rows[i][i])
    return result


def stationary(pins):
    m=len(PAIRS)
    mat=[[0]*m for _ in range(m)]
    source=[0]*m
    for i,pair in enumerate(PAIRS):
        if set(pair)&set(pins):
            mat[i][i]=2
            source[i]=2*int(pair==pins)
        for edge in EDGES:
            dest=INDEX[swap(pair,edge)]
            if i!=dest:
                mat[i][i]+=1
                mat[i][dest]-=1
    data=exact_solve(mat,source)
    for i,row in enumerate(mat):
        assert sum(x*y for x,y in zip(row,data))==source[i]
    mat=np.array(mat)
    # The substochastic two-index history uses a source term on simultaneous
    # reload. A single line survival separately bounds sensitivity to arbitrary
    # initial material, measured on up to three queried sites.
    L=np.eye(12)
    for a in range(12):
        if a in pins:L[a,a]-=1/31
        for edge in EDGES:
            b=perm(a,edge)
            if a!=b:
                L[a,a]-=1/62
                L[a,b]+=1/62
    initial={}
    M=np.eye(m)-mat/62
    w=np.array(list(map(float,data)))
    for t in STOPS:
        stop=w-np.linalg.matrix_power(M,t)@w
        maximum=min(1.,3*np.max(np.linalg.matrix_power(L,t)@np.ones(12)))
        initial[str(t)]={'largest_sibling_difference_from_stationarity':float(np.max(abs(w-stop))),
                         'three_stock_arbitrary_initial_error_bound':float(maximum)}
    return data,initial


def read(pair, pool):
    return pool[INDEX[tuple(sorted(pair))]]


def prob_banks(pins,weights,source,calendars=True):
    f,h=STANDARDS[source]
    def S(e):
        return 1/3+(f-1/3)*read(e,weights)
    def P(group):
        v=sum(read(e,weights) for e in combinations(sorted(group),2))
        return 1/9+(f/3-1/9)*v
    edges={}
    for edge in EDGES:
        a=S(edge)
        rec={'negative':(1-a)/2,'trace_fidelity':1/9+(h-1/9)*read(edge,weights)}
        if calendars and not set(edge)&set(pins):
            # One native full-cell appointment occurs between the two actual
            # reads. The first sign is retained even on a refusal.
            adj=[k for k in EDGES if len(set(k)&set(edge))==1]
            b=a
            cov=1.
            for k in adj:
                reached=swap(edge,k)
                b+=((S(reached)+S(swap(reached,edge)))/2-a)/62
                cov+=(P(set(edge)|set(k))-1)/62
            rec['two_signs']=[(1+s*a+t*b+s*t*cov)/4 for s,t in [(1,1),(1,-1),(-1,1),(-1,-1)]]
            rec['reset_between']=[(1+s*a)*(1+t*a)/4 for s,t in [(1,1),(1,-1),(-1,1),(-1,-1)]]
            rec['connected_with_postread_marginal']=cov-a*b
        edges[','.join(map(str,edge))]=rec
    faces={}
    for face in FACES:
        total=sum(read(e,weights) for e in combinations(face,2))
        faces[','.join(map(str,face))]={'cycle_X':P(face),'cycle_Y':0.,'volume_singlet':(1-total)/27+total*(1-f)/18}
    return {'edges':edges,'faces':faces}


def choose_sources():
    distances={0:0}
    sites=[0]
    for s in sites:
        for v in carrier.cell().neighbours[s]:
            if v not in distances:
                distances[v]=distances[s]+1
                sites.append(v)
    return [(0,min(q for q,r in distances.items() if r==k)) for k in (1,2,3)]


def take(rng,probs):
    p=np.asarray(probs,float)
    assert abs(sum(p)-1)<1e-12 and min(p)>-1e-13
    return rng.multinomial(SHOTS,p.clip(0)/sum(p.clip(0))).tolist()


def acquire_station(rng,theory):
    bank={}
    for name,rows in theory.items():
        outs={}
        for side in ['edges','faces']:
            outcomes={}
            for loc,r in rows[side].items():
                counts={}
                for key,p in r.items():
                    if key.startswith('connected'): continue
                    if isinstance(p,list):counts[key]=take(rng,p)
                    else:
                        yes=(1+p)/2 if key.startswith('cycle') else p
                        counts[key]=take(rng,[yes,1-yes])
                outcomes[loc]=counts
            outs[side]=outcomes
        bank[name]=outs
    return bank


def run():
    cases={}
    labs={str(s):{} for s in SEEDS}
    rngs=[np.random.default_rng(s) for s in SEEDS]
    for radius,pins in enumerate(choose_sources(),1):
        data,stops=stationary(pins)
        w=list(map(float,data))
        theory={k:prob_banks(pins,w,k) for k in STANDARDS}
        cut=[float(pair==pins) for pair in PAIRS]
        theory['unchanged_delivered_stocks']=prob_banks(pins,cut,'trace',False)
        theory['single_launch_no_reload']=prob_banks(pins,[1/66]*len(PAIRS),'trace',False)
        cases[str(radius)]={'address':pins,'sibling_weights':[str(x) for x in data],
                            'finite_initial_convergence':stops,'theory':theory}
        for s,rng in zip(SEEDS,rngs):labs[str(s)][str(radius)]=acquire_station(rng,theory)
    return {'shots':SHOTS,'ordered_pairs':PAIRS,'offered_edges':EDGES,'observed_faces':FACES,
            'stationary_cases':cases,'simulated_stations':labs}
