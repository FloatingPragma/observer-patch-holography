"""Use a local hand and an independently read stationary energy contrast."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS


OUT = Path(__file__).with_name("local-rest-weighing.json")
FIXTURE = next(p/"large-defect-collider/docs/LSS/data/compact-cells.json" for p in OUT.parents
               if (p/"large-defect-collider/docs/LSS/data/compact-cells.json").is_file())
N = 1 << 29
L = (5-sqrt(5))/2
EPS = sqrt(log(2*65536/.01)/(2*N))
TIMES = np.r_[np.arange(81)/40,2.37,2.83]


def operator(n,edges):
    a,b=np.array(edges).T
    diagonal=np.bincount(np.r_[a,b],minlength=n)
    row,col=np.r_[a,b,np.arange(n)],np.r_[b,a,np.arange(n)]
    vals=np.r_[-np.ones(2*len(a)),17*diagonal]
    return coo_matrix((vals,(row,col)),shape=(n,n)).tocsr()


def clock_generator(local):
    h=operator(12,local).toarray()/2
    e,u=eigh(h)
    one=np.ones(12)/sqrt(12)
    group=u[:,abs(e-40-L)<1e-9]
    v=group@group[0]
    v/=np.linalg.norm(v)
    assert abs(v[0]-.5)<1e-12 and np.linalg.norm(h@v-(40+L)*v)<1e-10
    assert np.linalg.norm(h@one-40*one)<1e-10
    return h,one,v


def phases(bright,offset,amp):
    z=((bright[:,0]/N-offset)+1j*(bright[:,1]/N-offset))/amp
    err=np.arcsin(np.clip(sqrt(2)*EPS/(amp*abs(z)),0,1))
    return z,err


def acquire_clock(h,one,v,rng):
    # Separate hand factor at the same local comparison epochs. The four
    # preparations use the same 12-port graph as the cell hand.
    counts=[]
    for t in TIMES:
        r=np.exp(-1j*L*t)
        xy=np.array([abs(one[0]+r*v[0])**2,abs(one[0]+1j*r*v[0])**2])/2
        if t in (0.,.5,2.37):
            full=np.column_stack((one+v,one+1j*v))/sqrt(2)
            actual=np.abs(expm_multiply(-1j*t*h,full)[0])**2
            np.testing.assert_allclose(actual,xy,atol=1e-12)
        counts.append(rng.binomial(N,np.clip(xy,0,1)))
    data=np.array(counts)
    z,err=phases(data,1/6,1/(4*sqrt(3)))
    theta=np.unwrap(np.angle(z))
    t=(theta-theta[0])/L
    radius=(err+err[0])/L
    assert np.all(abs(t-TIMES)<=radius)
    return {"XY_at_local_comparison_epochs":data.tolist(),
            "elapsed_intervals_from_hand":np.c_[t-radius,t,t+radius].tolist()}


def interferometer(h0,h1,u,elapsed,rng):
    base=float(np.vdot(u,h0@u).real)
    active=float(np.vdot(u,h1@u).real)
    np.testing.assert_allclose(h0@u,base*u,atol=1e-10)
    np.testing.assert_allclose(h1@u,active*u,atol=1e-10)
    gap=active-base
    v=np.exp(-1j*gap*TIMES)
    for i in (20,80,81,82):
        a=expm_multiply(-1j*TIMES[i]*h0,u)
        b=expm_multiply(-1j*TIMES[i]*h1,u)
        assert abs(np.vdot(a,b)-v[i])<2e-10
    counts=rng.binomial(N,np.clip((1+np.c_[v.real,v.imag])/2,0,1))
    z,err=phases(counts,.5,.5)
    end=80
    theta=np.unwrap(np.angle(z[:end+1]))
    assert np.max(np.abs(np.diff(theta)))+2*max(err)<pi
    delta=theta[0]-theta[end]
    r=err[0]+err[end]
    lo,t,hi=elapsed[end]
    candidates=[x/y for x in (delta-r,delta+r) for y in (lo,hi)]
    box=[min(candidates),float(delta/t),max(candidates)]
    assert box[0]<=gap<=box[2]
    checks=[]
    for i in (81,82):
        a,t,b=elapsed[i]
        expected=-(box[1]*t)
        corners=[-x*y for x in (a,b) for y in (box[0],box[2])]
        radius=max(abs(c-expected) for c in corners)+err[0]+err[i]
        difference=float(np.angle(z[i]*z[0].conjugate()*np.exp(-1j*expected)))
        assert abs(difference)<=radius
        checks.append({"held_epoch":i,"phase_residual_after_predicting":difference,"phase_allowance":radius})
    return {"XY_counts":counts.tolist(),"phase_energy_from_hand_interval":box,
            "held_blind_phase_checks":checks}


def panel(f,local,rng):
    n=12*len(f["cells"])
    mouths=f["cells"][0]["mouths"]
    K={tuple(sorted(x)) for x in local}
    antipodal=[]
    for a,b in combinations(range(12),2):
        if a in mouths or b in mouths or (a,b) in K:
            continue
        a_to={next(iter(set(e)-{a})) for e in K if a in e}
        b_to={next(iter(set(e)-{b})) for e in K if b in e}
        if not a_to.intersection(b_to):
            antipodal.append((a,b))
    assert len(antipodal)>=2
    bits=np.zeros(n,dtype=int)
    bits[list(antipodal[0])]=1
    bits[list(antipodal[1])]=-1
    u=bits/2
    body=list(local)
    outside=[(12*i+a,12*i+b) for i in range(1,len(f["cells"])) for a,b in local]
    link=[(12*i+a,12*j+b) for i,a,j,b in f["gateways"]]
    assert {a for e in link for a in e if a<12}==set(mouths)
    Hpark=operator(n,outside+link)/2
    Hpark_closed=operator(n,outside)/2
    Hheld=operator(n,outside+body)/2
    Hopen=operator(n,outside+body+link)/2
    assert np.array_equal(2*(Hopen@bits),86*bits)
    assert np.array_equal(2*(Hheld@bits),86*bits)
    assert not np.any(Hpark@bits)
    bright=np.eye(1,n,mouths[0],dtype=float).ravel()
    locality=[]
    for t in (0.,.5,1.,2.,3.):
        rows=[]
        for wave in (u,bright):
            x=expm_multiply(-1j*t*Hopen,wave)
            w=abs(x)**2
            probs=np.r_[w[:12],sum(w[12:])]
            values=rng.multinomial(N,probs/probs.sum())
            rows.append(values.tolist())
        locality.append({"hand_exposure_booking":t,"compact_then_bright_12_ports_and_outside":rows})
    assert all(row["compact_then_bright_12_ports_and_outside"][0][-1]==0 for row in locality)
    assert any(row["compact_then_bright_12_ports_and_outside"][1][-1]>N/100 for row in locality)
    hand=acquire_clock(*clock_generator(local),rng)
    elapsed=hand["elapsed_intervals_from_hand"]
    contrasts={}
    shift=2*eye(n,format="csr")
    for k,h,ref in (("open_surroundings",Hopen,Hpark),("parked_surroundings",Hheld,Hpark_closed),
                    ("common_unmeasured_stock_offset",Hopen+shift,Hpark+shift)):
        contrasts[k]=interferometer(ref,h,u,elapsed,rng)
    assert all(x["phase_energy_from_hand_interval"][0]<=43<=x["phase_energy_from_hand_interval"][2] for x in contrasts.values())
    # Independent sharp-load and odd-swap meters for the same mode. On a
    # vacant focus both channels are dark. In the parked same-stock arm the
    # relevant switched bonds make no energy contribution.
    rows=[]
    for a,b in body:
        contrast=abs(u[a])**2+abs(u[b])**2
        odd=abs(u[a]-u[b])**2/2
        rows.append(rng.binomial(N,[contrast,odd]).tolist())
    # A separate all-vacant comparison: both ports are empty and swapping
    # them is identity. Both pointers therefore have deterministic zeros.
    blank=rng.binomial(N,np.zeros((len(body),2))).tolist()
    meter=(sum(8*a+b for a,b in rows)-sum(8*a+b for a,b in blank))/N
    err=9*len(rows)*EPS
    assert abs(meter-43)<err
    return {"board":f["board"],"footprint":f["id"],"local_observer":f["cells"][0]["offset"],
            "mouths":mouths,"local_compact_signs":bits[:12].tolist(),"locality_records":locality,
            "commissioned_same_observer_hand":hand,"reference_phase_comparisons":contrasts,
            "switched_native_internal_bonds":body,"bond_energy_counts_load_then_exchange_odd":rows,
            "vacant_bond_control_counts_load_then_exchange_odd":blank,
            "bond_energy_interval":[meter-err,meter,meter+err]}


def run():
    raw=FIXTURE.read_bytes()
    x=json.loads(raw)
    local=list(map(tuple,x["internal"]))
    assert {tuple(sorted(e)) for e in local}=={tuple(sorted(e)) for e in CELL_SEAMS}
    picked=[next(f for f in x["cases"] if f["board"]==board) for board in ("l13","l202")]
    rng=np.random.default_rng(202612032318)
    return {"scope":"Stationary tagged weak-stock preparations on registered cell wiring. The declared rest-weighing reference is a parked same-stock arm and the separately measured vacant switched-bond control. Local hand and Ramsey switch commissioned; no claim of native proper-time calibration or free-particle mass.",
            "input_sha256":sha256(raw).hexdigest(),"samples_per_bank":N,"hand_gap_per_declared_exchange_time":L,
            "nominal_bookings_not_used_in_energy_estimator":TIMES.tolist(),
            "panels":[panel(f,local,rng) for f in picked]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify",action="store_true")
    check=ap.parse_args().verify
    raw=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if check:
        assert raw==OUT.read_text()
        print("Verified stationary localization, same-observer hand, held phases and independent rest-weighing bank.")
    else:
        OUT.write_text(raw)
