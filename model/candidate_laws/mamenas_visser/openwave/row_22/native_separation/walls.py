"""Test native sector walls, signed transport, passive cooling, and dimensional anchors."""
import argparse
import hashlib
import json
import math
from itertools import product
from pathlib import Path

import numpy as np

from model.executable_model import federation
from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators
from .instrument import EYE, SWAP, plate, internal_edge
from .__main__ import products

HERE=Path(__file__).resolve().parent
FREEZE="1ff647514d0298c7affc2362e60cd6ef47c4b600bbff297a5ab1b7663ff1fba6"
N=2**20


def word_test():
    count=0
    for n in range(1,13):
        for word in product((0,1),repeat=n):
            wall=[i for i,(a,b) in enumerate(zip((0,*word),(*word,0),strict=True)) if a!=b]
            if len(wall)==2:
                if sum(word)!=wall[1]-wall[0]:raise ArithmeticError("two-wall interval has different tag count")
                count+=1
    return count


def charge_checks():
    b=federation(2)
    edges={(i%12,j%12) for x,y in b.seams for i,j in ((x,y),(y,x))}
    q=np.kron(law.SECTORS[1],np.eye(6))+np.kron(np.eye(6),law.SECTORS[1])
    err=0.
    offset_error=0.
    phase=np.exp(.637j)
    offset=law.SECTORS[0]+phase*law.SECTORS[1]
    for e in edges:
        for active in (0,1):
            local=operators(*e,active)
            Ks=law.pair_kraus(local)
            altered=law.pair_kraus(tuple(offset@k for k in local))
            for sign in (1,-1):
                for j,(k,changed) in enumerate(zip(Ks,altered,strict=True)):
                    branch=k@(EYE+sign*SWAP)/2
                    err=max(err,float(np.max(abs(branch@q-q@branch))))
                    shifted=changed@(EYE+sign*SWAP)/2
                    offset_error=max(offset_error,float(np.max(abs(shifted-phase**(j//2+j%2)*branch))))
    if max(err,offset_error)>2e-13:raise ArithmeticError("wall count or sector phase audit failed")
    return {"tested_orientations":len(edges),"max_branch_count_commutator":err,
            "sector_offset_angle":.637,"sector_phase_kraus_equivalence_residual":offset_error}


def log_flow(path,rng):
    n=max(path)+1
    delta=np.zeros(n,int);delta[path[0]]+=1;delta[path[-1]]-=1
    ledger={};words=[]
    for a,b in zip(path,path[1:]):
        pair=tuple(sorted((a,b)));signed=1 if a<b else -1
        events=[]
        while True:
            v=int(rng.integers(4))
            sign=1-2*(v//2);moved=v%2
            events.append([sign,moved])
            if moved:break
        words.append(events)
        ledger[pair]=ledger.get(pair,0)+signed
    div=np.zeros(n,int)
    for (a,b),s in ledger.items():div[a]+=s;div[b]-=s
    if not np.array_equal(div,delta):raise ArithmeticError("source and recorded crossings disagree")
    return {"route":path,"sign_moved_per_offer":words,"nonzero_net_edges":[[a,b,v] for (a,b),v in ledger.items() if v],
            "initial_minus_final_tag":{str(i):int(x) for i,x in enumerate(delta) if x},
            "mod3_current_conservation":bool(np.all((div-delta)%3==0))}


def scales(gap,bank):
    base=HERE.parents[1]
    radius=json.loads((base/"observer_metrology/charge_radius/results.json").read_bytes())
    mu=json.loads((HERE.parents[5]/"model/experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/results.json").read_bytes())
    arm=radius["labs"][bank]
    physical=mu["physical_inputs"]
    anchor=mu["runs"]["L12"]["meshes"]["64"]["labs"][bank]["spectra"][2]["moving"][0]
    mev=physical["middle_role_mass_MeV_c2"]
    mass=anchor["interval"]
    R,u=radius["proton_radius_fm"]
    lo,hi=gap
    energy=[lo*mev/mass[1]/1000,hi*mev/mass[0]/1000]
    rows={}
    for name,channel in arm["levels"]["12"].items():
        central,l,h=channel["proton"]["readouts"]["radius"]["reading"]
        err=3*arm["calibration"]["gain_error"]
        ell=[R/math.sqrt(h+err),R/math.sqrt(l-err)]
        rows[name]={"anchor_length_fm_per_face_edge_central":R/math.sqrt(central),
                    "anchor_length_at_central_physical_radius":ell,"relative_input_standard_uncertainty":u/R,
                    "conditional_installed_tension_GeV_fm":[energy[0]/ell[1],energy[1]/ell[0]]}
    return {"middle_moving_standard_interval":mass,"muon_MeV":mev,"muon_standard_uncertainty":physical["standard_uncertainty"],
            "rung_GeV_if_one_maximal_offer_equals_one_guide_clock_unit":energy,"proton_face_scales":rows}


def run():
    if hashlib.sha256((HERE/"WALL_DESIGN.md").read_bytes()).hexdigest()!=FREEZE:
        raise ValueError("changed wall design")
    roots=HERE.parents[1]
    primary=json.loads((HERE/"results.json").read_bytes())
    b=federation(2);route=products(b)[64]
    eps=math.sqrt(math.log(2*2048/.01)/(2*N))
    extra=[]
    for bank,seed in enumerate((221061,221062)):
        rng=np.random.default_rng(seed)
        signs=rng.multinomial(N,[.25]*4).tolist()
        if max(abs(v/N-.25) for v in signs)>eps:raise ArithmeticError("joint sign/movement calibration")
        records={}
        for d in (1,2,4,8,16):
            e,m=[],[]
            for station in route[1:d+1]:
                u,g,frame,_=plate(internal_edge(b,station))
                cold=abs((u@frame[:,0]).reshape(2,3,3))**2
                hot=abs((u@frame[:,1]).reshape(2,3,3))**2
                if abs(cold[0,0,0]-1)>1e-12 or abs(hot[:,:,1].sum()-.5)>1e-12:
                    raise ArithmeticError("native cooling receiver missed a one-rung transfer")
                e.append(float(g[1]));m.append(int(station))
            shots={}
            for steps in (0,1,4,8):
                remaining=2.**-steps
                p=np.array([math.comb(d,j)*remaining**j*(1-remaining)**(d-j) for j in range(d+1)])
                counts=rng.multinomial(N,p).tolist()
                if max(abs(counts[j]/N-p[j]) for j in range(d+1))>eps:raise ArithmeticError("cooled wall counts")
                shots[str(steps)]={"hot_remaining_counts_0_through_d":counts,
                        "cold_remaining_counts_0_through_d":[N]+[0]*d,"wall_reads_unchanged":N,
                        "hot_old_rungs_in_stores":d*(1-remaining),"hot_remaining_rungs":d*remaining,
                        "hot_empirical_remaining_mean":sum(j*v for j,v in enumerate(counts))/N}
            records[str(d)]={"sector_one_stations":m,"within_sector_gaps":e,"cooling":shots}
        flows={}
        for key,record in primary["boards"].items():
            RR=record["labs"][bank]["routes"]
            r=RR[str(record["source_zero_eccentricity"])]["route"]
            t=[r[0],r[1],r[0],*r[1:]]
            x,y=log_flow(r,rng),log_flow(t,rng)
            if x["nonzero_net_edges"]!=y["nonzero_net_edges"]:raise ArithmeticError("detour changed signed flux")
            ni=sum(a//12==c//12 for a,c in zip(r,r[1:]));ng=len(r)-1-ni
            flows[key]={"short":x,"out_and_back":y,"internal_and_gateway_counts":[ni,ng],
                        "same_face_anchor_rod_lengths_in_common_edge_units":[ni+ng,ni+2*ng]}
        extra.append({"seed":seed,"ordered_sign_plus_hold_move_minus_hold_move":signs,"cooling":records,
                      "routing":flows,"dimensioned_conditionals":scales(primary["positive_gap_99_from_independent_clock"][bank],bank)})
    paths=[HERE/"WALL_DESIGN.md",Path(__file__),HERE/"results.json",roots/"observer_metrology/charge_radius/results.json",
           HERE.parents[5]/"model/experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/results.json"]
    return {"schema":"mv22.native_two_wall_test.v1","sources":{str(p.relative_to(HERE.parents[5])):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
            "two_wall_words_checked":word_test(),"native_number":charge_checks(),"samples":N,"bin_frequency_radius_99":eps,"labs":extra}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--write",action="store_true")
    args=parser.parse_args();dst=HERE/"walls.json";d=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.write:dst.write_text(d)
    elif dst.read_text()!=d:raise ValueError("wall result differs")
    else:print("reproduced walls.json")


if __name__=="__main__":main()
