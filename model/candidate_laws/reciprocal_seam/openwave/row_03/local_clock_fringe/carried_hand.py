"""Compare the elapsed reading carried by the tagged stock with local hands."""

import argparse
import json
from itertools import product
from math import atan2, exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ...row_01.fragmentation.measure import hash_file
from ...row_02.reservoir_phase import path_embedding, source
from ....spacetime.rank_attachment import PORT_SHA
from .attachments import archive, hand_chip

HERE = Path(__file__).resolve().parent
OUT = HERE / "carried-hand.json"
A, B, PARTNER = 1597149965, 1597149962, 1597149967
SEED, SHOTS = 2026120323, 1 << 20
TICK = pi/6
BIASES = (2,4)
BIT_ORDER = tuple(product((-1,1), repeat=3))
PAULI = (
    np.array([[0,1],[1,0]],complex),
    np.array([[0,-1j],[1j,0]],complex),
    np.diag([1,-1]),
)
IDENTITY = np.eye(2)


def auth(material, ports):
    evidence=archive(material,A,B)
    assert hash_file(ports)==PORT_SHA
    rawkeys=np.memmap(material/"keys.u64",mode="r",dtype="<u8")
    mouths=np.memmap(ports,mode="r",dtype="u1",shape=(len(rawkeys),3))
    result={}
    for address in (A,B):
        idx=int(rawkeys.searchsorted(np.uint64(address)))
        assert int(rawkeys[idx])==address
        result[str(address)]=list(map(int,mouths[idx]))
    return {"archive":evidence,"native_ports_sha256":PORT_SHA,"material_ports_by_gateway_slot":result}


def plan(raw):
    rows=raw["archive"]["compared_rows"]
    a,b=(rows[str(v)] for v in (A,B))
    i,j=a["peers"].index(B), b["peers"].index(A)
    l,r=a["primary_bytes"][i], b["primary_bytes"][j]
    assert l==1 and r==4
    assert a["enrollment"]>>i&b["enrollment"]>>j&1
    mounts=raw["material_ports_by_gateway_slot"]
    seams={tuple(sorted(e)) for e in CELL_SEAMS}
    rails=[]
    for owner,slot in ((A,i),(B,j)):
        used=mounts[str(owner)]
        start=used[slot]
        spare=min(p for p in range(12) if p not in used and tuple(sorted((start,p))) in seams)
        rails.append(((owner,start),(owner,spare)))
    # Four-dimensional one-stock space ordered (A0,A1,B0,B1). Move the
    # first amplitude through the gateway into scratch port B1, then move
    # the second through the same link. The final local swap restores order.
    word=((0,2),(2,3),(1,0),(0,2),(2,3))
    register=rails[0]+rails[1]
    for p,q in word:
        a,b=register[p], register[q]
        if a[0]==b[0]:
            assert tuple(sorted((a[1],b[1]))) in seams
        else:
            assert {a,b}=={rails[0][0],rails[1][0]}
    return rails,word


def gate(n,i,j,dwell):
    H=np.zeros((n,n),dtype=complex)
    H[np.ix_([i,j],[i,j])]=KAPPA*IDENTITY+(IDENTITY-PAULI[0])/2
    return expm(-1j*dwell*H)


def transport(word):
    u=np.eye(4,dtype=complex)
    ideal=np.eye(4,dtype=complex)
    for i,j in word:
        g=gate(4,i,j,pi)
        permutation=np.eye(4)
        permutation[[i,j]]=permutation[[j,i]]
        np.testing.assert_allclose(g,permutation,atol=1e-14,rtol=0)
        u=g@u
        ideal=permutation@ideal
    np.testing.assert_allclose(u,ideal,atol=4e-14,rtol=0)
    np.testing.assert_allclose(u[:,:2],np.eye(4)[:,[2,3]],atol=4e-14,rtol=0)
    np.testing.assert_allclose(u.conj().T@u,np.eye(4),atol=4e-14,rtol=0)
    return u


def station_bank(rng, stages, owners=(A,B)):
    H,preps=hand_chip()
    epochs=np.arange(45)*TICK
    menu=np.array([np.concatenate([abs((expm(-1j*t*H)@p)[0])**2 for p in preps]) for t in epochs])
    d=np.linalg.norm(menu[:,None]-menu[None,:],axis=2)
    minimum=float(np.min(d[np.triu_indices(len(menu),1)]))
    assert minimum>.035
    # Four frequency/quadrature estimates per stamp. If each error is
    # below minimum/4, their joint vector is closer to the correct grid point.
    error=4*len(stages)*8*exp(-2*SHOTS*(minimum/4)**2)
    checks={}
    for label,elapsed in stages.items():
        banks=[]
        for address,bias in zip(owners,BIASES,strict=True):
            chips=rng.binomial(SHOTS,menu[[bias,bias+elapsed]])
            fit=np.argmin(np.linalg.norm(chips[:,None]/SHOTS-menu[None,:],axis=2),axis=1)
            assert int(fit[1]-fit[0])==elapsed
            banks.append({"owner":address,"raw_start_and_end_slow_xy_fast_xy":chips.tolist(),
                          "read_elapsed_pulses":int(fit[1]-fit[0])})
        checks[label]=banks
    return {"decoded_records":checks,"held_clock_grid_points":len(menu),
            "minimum_menu_separation":minimum,"upper_bound_for_any_station_stamp_error":error}


def read_stock(rng,state,location,original=True):
    sl=slice(2*location,2*location+2)
    occupied=float(np.vdot(state[sl],state[sl]).real)
    assert abs(occupied-1)<4e-14
    h=np.array([[1,1],[1,-1]])/sqrt(2)
    w=h@state[sl]
    psi=np.array([0,1,-1,0])/sqrt(2)
    rho=np.outer(psi,psi) if original else np.eye(4)/4
    rho=np.kron(np.outer(w,w.conj()),rho)
    rows=[]
    stats=[]
    for hand_axis,hand_op in enumerate(PAULI[:2]):
        bank=[]
        for weak_op in PAULI:
            p=[]
            for a,s,t in BIT_ORDER:
                p.append(np.trace(np.kron(np.kron((IDENTITY+a*hand_op)/2,(IDENTITY+s*weak_op)/2),
                                          (IDENTITY+t*weak_op)/2)@rho).real)
            p=np.array([*p,1-occupied]).clip(0,1)
            p[p<1e-24]=0
            counts=rng.multinomial(SHOTS,p/p.sum())
            if original:
                assert all(s!=t or n==0 for (_,s,t),n in zip(BIT_ORDER,counts[:8],strict=True))
            bank.append(counts.tolist())
        stats.append(sum(a*n for (a,_,_),n in zip(BIT_ORDER,bank[2][:8],strict=True))/SHOTS)
        rows.append(bank)
    return {"detected_owner":(A,B)[location],"original_partners_measured":original,
            "stock_clock_cosine_and_sine": [stats[0],-stats[1]],
            "joint_counts_by_hand_XY_weak_XYZ_and_signs_then_missing_tag":rows}


def run(raw):
    booking,heralds=source()
    assert booking==(A,B,PARTNER)
    path_embedding()
    # Compare the state of the clock on separate replicas. Taking a clock
    # read here never reveals a branch of the original unobserved fringe.
    assert np.max(abs(heralds.sum(axis=1)-IDENTITY/2))<1e-14
    rails,word=plan(raw)
    u=transport(word)
    rng=np.random.default_rng(SEED)
    start=np.eye(4,dtype=complex)[:,0]
    wait=gate(4,0,1,2*TICK)
    after=gate(4,2,3,3*TICK)
    transfer_ticks=6*len(word)
    protocols={
        "read_at_launch":(0,start,0,0),
        "hold_at_source":(0,wait@start,2,2),
        "hold_then_transfer":(1,u@wait@start,2+transfer_ticks,2),
        "hold_transfer_then_hold_at_receiver":(1,after@u@wait@start,5+transfer_ticks,5),
        "stay_at_source_through_equal_booked_exposure":(
            0,gate(4,0,1,(2+transfer_ticks)*TICK)@start,2+transfer_ticks,2+transfer_ticks),
    }
    clocks=station_bank(rng,{name:p[2] for name,p in protocols.items()})
    evidence={}
    radius=sqrt(2*log(2*40/.01)/SHOTS)
    for name,(loc,state,_,different) in protocols.items():
        row=read_stock(rng,state,loc)
        cs=row["stock_clock_cosine_and_sine"]
        np.testing.assert_allclose(cs,[np.cos(different*TICK),np.sin(different*TICK)],rtol=0,atol=radius)
        row["stock_hand_angle_modulo_full_turn"]=atan2(cs[1],cs[0])
        row["two_station_hand_records"]=clocks["decoded_records"][name]
        evidence[name]=row
    transfer_read=evidence["hold_then_transfer"]["stock_clock_cosine_and_sine"]
    held_read=evidence["stay_at_source_through_equal_booked_exposure"]["stock_clock_cosine_and_sine"]
    assert transfer_read[0]-held_read[0]>0.99
    assert (transfer_read[0]+held_read[0])**2+(transfer_read[1]+held_read[1])**2<8*radius**2
    control=read_stock(rng,u@wait@start,1,False)
    assert any(n for m in control["joint_counts_by_hand_XY_weak_XYZ_and_signs_then_missing_tag"]
               for a in m for (_,s,t),n in zip(BIT_ORDER,a[:8],strict=True) if s==t)
    return {"scope":"Commissioned coherent port-mode routing and two independent local mode-hand comparisons on an "
                    "authenticated Level 202 tag. Realizes stock-carried receipt timing on the holds. "
                    "Elapsed programmed pulses do not realize a single stock clock across the transfer. "
                    "No physical proper duration or rest energy identified.",
            "archive":raw,"source_vacancy_partner":booking,"ordered_local_ports":rails,
            "swap_word_by_index":word,"observed_stock_joint_sign_order_hand_active_partner":BIT_ORDER,
            "station_decoder_menu":{k:v for k,v in clocks.items() if k!="decoded_records"},
            "shots_per_setting":SHOTS,"simultaneous_stock_sign_error_bound":radius,
            "same_tag_readouts":evidence,"mode_matched_replacement":control}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--material",type=Path)
    p.add_argument("--ports",type=Path)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    assert bool(args.material)==bool(args.ports)
    assert args.material or not args.write
    raw=auth(args.material,args.ports) if args.material else json.loads(OUT.read_text())["archive"]
    result=json.dumps(run(raw),indent=2,allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text()==result,"Stored carried-hand receipt differs"
    print("Same-tag carried hand and station clocks verified")
