"""Static pair calorimetry and the range of bounded local readings."""
from collections import deque
from itertools import product
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.executable_model import cell, federation
from ...clock_readout import run_cli
from .instrument import SOURCES, audit_moves, hop_trace, internal_edge, law, plate, sector_energies, table

HERE=Path(__file__).resolve().parent
DESIGN_SHA="a27130efe5d7794c8368eb36067f2edcd236b2391916627fec651ed5a4b065ce"
N=2**20
EPS=math.sqrt(math.log(2*32768/.01)/(2*N))


def products(board):
    parent=np.full(board.n,-1,int); dist=np.full(board.n,-1,int)
    parent[0]=0;dist[0]=0;q=deque([0])
    while q:
        p=q.popleft()
        for n in sorted(board.neighbours[p]):
            if parent[n]!=-1:continue
            parent[n]=p;dist[n]=dist[p]+1;q.append(n)
    routes={}
    for d in range(1,int(max(dist))+1):
        p=int(np.flatnonzero(dist==d)[0]);r=[p]
        while p:
            p=int(parent[p]);r.append(p)
        routes[d]=r[::-1]
    return routes


def bank(rng,prob):
    p=np.asarray(prob).ravel()
    if p.min()<-1e-13 or abs(p.sum()-1)>2e-12:raise ArithmeticError("unphysical table")
    p=np.maximum(p,0)
    c=rng.multinomial(N,p/p.sum())
    if max(abs(c/N-p))>EPS:raise ArithmeticError("signed-count family misses calculation")
    return c.tolist()


def assay(board,a,b,rng):
    e,f=internal_edge(board,a),internal_edge(board,b)
    MA,MB=plate(e)[2],plate(f)[2]
    i,d,j,k,u,v=np.indices((2,3,3,2,3,3))
    arms={}
    for name,C in SOURCES.items():
        before=abs(MA.conj().T@C@MB.conj())**2
        for cut in ([False,True] if name=="trace" else [False]):
            p=table(e,f,C,cut)
            draws=bank(rng,p)
            freq=np.array(draws).reshape(p.shape)/N
            # Normalize each bounded read as an indicator average (divide by range).
            material=d+j+u+v
            stored=j+v
            mr=float(np.sum(p*material));sr=float(np.sum(p*stored))
            if not cut and max(abs(mr-2),abs(sr-1))>1e-12:
                raise ArithmeticError("unexpected passive two-plate energy")
            if cut and abs(sr)>1e-12:raise ArithmeticError("cut still transports")
            vals={"initial_level_probs":before.ravel().tolist(),"initial_level_counts":bank(rng,before),
                  "input_joint_level_axes":["A","B"],"all_final_counts":draws,
                  "spectrum_shape":list(p.shape),"all_final_computed":p.ravel().tolist(),
                  "out_of_enrolled_sector_count":0,"donors_and_stores_rungs":mr,
                  "stores_alone_rungs":sr,"stores_observed_rungs":float(np.sum(freq*stored)),
                  "whole_observed_rungs":float(np.sum(freq*material))}
            arms[name+("_cut" if cut else "")]=vals
    A=np.array(arms["trace"]["all_final_computed"])
    B=np.array(arms["cyclic"]["all_final_computed"])
    return {"local_seams":[e,f],"measured_gap_each":[plate(e)[1][1],plate(f)[1][1]],
            "trace_cyclic_total_variation_whole_record":float(sum(abs(A-B))/2),"arms":arms}


def flux_enumeration():
    edges=[(0,1),(1,2),(2,3),(0,4),(4,5),(5,3),(1,4)]
    vertices=range(6)
    lowest={}
    for flow in product(range(3),repeat=len(edges)):
        div=[0]*6
        for (a,b),x in zip(edges,flow,strict=True):div[a]+=x;div[b]-=x
        q=[v%3 for v in div]
        if q.count(1)!=1 or q.count(2)!=1:continue
        key=(q.index(1),q.index(2))
        cost=sum(x!=0 for x in flow)
        lowest[key]=min(lowest.get(key,math.inf),cost)
    for a in vertices:
        seen={a:0};queue=deque([a])
        while queue:
            h=queue.popleft()
            for x,y in edges:
                if h not in (x,y):continue
                k=x+y-h
                if k not in seen:seen[k]=seen[h]+1;queue.append(k)
        if any(lowest[a,b]!=seen[b] for b in vertices if b!=a):
            raise ArithmeticError("mod-three flux minimum missed shortest path")
    return {"edges":edges,"all_words":3**len(edges),"all_directed_source_pairs":len(lowest),
            "example_0_to_3_minimum":lowest[0,3]}


def connected_local():
    # Complete two-address reductions for every incidence class of the four cohorts.
    t0,t1=[p/3 for p in law.SECTORS]
    by={}
    for name,C in SOURCES.items():
        both=np.zeros((6,6),complex);both[3:,3:]=C
        bell=np.outer(both.ravel(),both.ravel().conj())
        vals={}
        for keys in [("other","other"),("A","other"),("other","B"),("A","B")]:
            ds=[]
            for A,B in [(1,1),(1,0),(0,1),(0,0)]:
                stocks=[t1 if (k=="A" and A) or (k=="B" and B) else t0 for k in keys]
                ds.append(bell if (A and B and keys==("A","B")) else np.kron(*stocks))
            delta=ds[0]-ds[1]-ds[2]+ds[3]
            vals["/".join(keys)]=float(np.linalg.norm(delta,ord=1))
        if max(v for k,v in vals.items() if k!="A/B")>1e-13:raise ArithmeticError("nonlocal connected response")
        by[name]=vals
    return by


def run():
    """Compare four complete static pin preparations on the intact finite carriers."""
    if hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()!=DESIGN_SHA:
        raise ArithmeticError("changed design")
    boards=[cell(),*(federation(i) for i in range(3))]
    oriented={(i%12,j%12) for b in boards for a,c in b.seams for i,j in [(a,c),(c,a)]}
    ops=audit_moves(sorted(oriented))
    route_rngs=[np.random.default_rng(n) for n in (220901,220902)]
    read_rngs=[np.random.default_rng(n) for n in (220911,220912)]
    ref=json.loads((HERE.parents[1]/"row_09/native_energy_transfer/results.json").read_bytes())
    g=ref["summary"]["1"]["native_clock_gap"]
    rows={}
    for b in boards:
        routes=products(b);dmax=max(routes)
        paircount=b.n*(b.n-1)//2
        gaperr=max(float(np.max(abs(sector_energies(b,i)[1]-np.array([0,g,2*g])))) for i in range(12))
        if gaperr>2e-11:raise ArithmeticError("changed local gap")
        labs=[]
        for rr,rg in zip(route_rngs,read_rngs,strict=True):
            traces={}
            for d,route in routes.items():
                words,done=hop_trace(rr,route)
                traces[str(d)]={"route":route,"aa_bb_ab_active_moved_per_offer":words,
                                "reached":done,"refusal_upper_bound":min(1.,(d-1)*2.**-20)}
            held={}
            for d in sorted({1,2,dmax}):
                r=assay(b,0,routes[d][-1],rg)
                # Each occupied positive-control link places one excitation next to a cold native store.
                detector,_,basis,_=plate(tuple(r["local_seams"][0]))
                link_prob=abs((detector@basis[:,1]).reshape(2,3,3))**2
                if (abs(link_prob[:,:,1].sum()-.5)>1e-12 or
                    abs(link_prob[:,0,1].sum()+link_prob[:,1,0].sum()-1)>1e-12):
                    raise ArithmeticError("an occupied flux link failed the passive work test")
                r["excited_link_sign_donor_store_probabilities"]=link_prob.ravel().tolist()
                probs=[math.comb(d,j)*.5**d for j in range(d+1)]
                r["gauss_link_total_donor_and_store_rungs"]=d
                r["gauss_link_store_half_transfer_counts"]=bank(rg,probs)
                held[str(d)]=r
            labs.append({"routes":traces,"static_plates":held})
        rows[str(b.cells)]={"ports":b.n,"edges":len(b.seams),"all_unordered_pairs":paircount,
                            "outside_adjacent_pair_count":paircount-len(b.seams),
                            "source_zero_eccentricity":dmax,"max_degree":int(b.degree.max()),
                            "max_local_energy_gap_error":gaperr,"labs":labs}
    paths=[HERE/"DESIGN.md",Path(__file__),HERE/"instrument.py",HERE.parents[2]/"candidate.py",
           HERE.parents[1]/"row_09/native_energy_transfer/results.json",HERE.parents[1]/"row_09/__main__.py",
           HERE.parents[5]/"model/experiments/mamenas_visser_formation/reference.py",
           HERE.parents[5]/"model/executable_model/carrier.py",
           *(HERE.parents[5]/"model/executable_model/carriers"/f"FEDERATION_LEVEL{i}.npz" for i in range(3))]
    return {"schema":"mv22.unrestricted_native_calorimeter.v1","inputs_sha256":{
                str(k.relative_to(HERE.parents[5])):hashlib.sha256(k.read_bytes()).hexdigest() for k in paths},
            "counts_per_bank":N,"bin_probability_radius_99":EPS,
            "final_axes":["A sign plus/minus","A donor level","A cold store level",
                          "B sign plus/minus","B donor level","B cold store level"],
            "route_seeds":[220901,220902],"static_seeds":[220911,220912],"move_channel":ops,
            "all_two_site_effects":connected_local(),"flux_control":flux_enumeration(),
            "gap_radius_units":g,"positive_gap_99_from_independent_clock":[l["gap_calibrations"][1]["positive_gap_interval_99"] for l in ref["labs"]],
            "summary":{k:{"tested_static_hops":list(v["labs"][0]["static_plates"]),"outside_contact_pairs":v["outside_adjacent_pair_count"],
                           "native_minimum_two_pin_excess_over_two_singles_rungs":0} for k,v in rows.items()},
            "boards":rows}


if __name__=="__main__":
    run_cli(__file__,run)
