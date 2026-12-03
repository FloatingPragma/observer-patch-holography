"""Try a low-mode recoil ledger with separate clocked displacement readers."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import expm_multiply

from .bound_pair_collision import bound_modes, graph_h, three_states
from .support_recoil import BASE, HOPS


OUT = Path(__file__).with_name("low-momentum-ledger.json")
SURVEY = 1 << 28
JOINT = 1 << 21
TOLERANCE = .1
COMPONENT_ERROR = sqrt(2*log(2*16384/.01)/SURVEY)


def hand(dwell,rng):
    # Independently read the two quadratures of the declared local material
    # reference, with checkpoints sufficiently close to resolve winding.
    # This tests transfer of an exchange duration, not native proper time.
    gap=(5-sqrt(5))/2
    count=int(np.ceil(dwell))
    expected=np.linspace(0,gap*dwell,count+1)
    xy=np.c_[np.cos(expected),np.sin(expected)]
    amp=1/(4*sqrt(3)); offset=1/6
    bright=rng.binomial(SURVEY,offset+amp*xy)
    z=((bright[:,0]+1j*bright[:,1])/SURVEY-offset*(1+1j))/amp
    radius=np.arcsin(sqrt(2)*COMPONENT_ERROR/(amp*abs(z)))
    assert max(abs(np.diff(expected)))+2*max(radius)<pi
    time=(np.unwrap(np.angle(z))[-1]-np.angle(z)[0])/gap
    err=(radius[0]+radius[-1])/gap
    assert time-err<=dwell<=time+err
    return {"readout_counts_X_Y":bright.tolist(), "registered_hand_gap":gap,"elapsed_interval":[time-err,time,time+err]}


def select_ring(p,rng):
    n=len(p["ring_material_ports"])
    route=[tuple(x) for x in p["ring_material_ports"]]
    s=tuple(p["opened_side_port"])
    e=p["restored_native_contacts"]
    assert len(e)==1
    u=route.index(next(tuple(x) for x in e[0] if tuple(x)!=s))
    rim=[(i,(i+1)%n) for i in range(n)]
    sites,E,B=bound_modes(n)
    loc,idx=three_states(n+1,list(combinations(range(n+1),2)))
    dims=len(loc)
    H=graph_h(loc,idx,rim)
    V=graph_h(loc,idx,rim+[(u,n)])-H
    ids=np.arange(n)
    signed=(ids+n//2)%n-n//2
    angle=2*pi*ids/n
    W=np.exp(1j*angle[:,None]*ids)/sqrt(n)
    wave=[]; signs=[]
    for aa,bb,cc in loc:
        a,b,c=[(r+1)%n if r<n else n for r in (aa,bb,cc)]
        wave.append(idx[min(a,b),max(a,b),c]);signs.append(1 if a<b else -1)
    T=coo_matrix((signs,(wave,np.arange(dims))),shape=(dims,)*2).tocsr()
    Ti=T.T.tocsr()
    assert (H@T-T@H).nnz==0 and (V@T-T@V).nnz>0
    pp={x:i for i,x in enumerate(sites)}
    on_ring=np.array([(a,b,c) for a,b,c in loc if n not in (a,b,c)])
    keep=np.array([idx[tuple(r)] for r in on_ring]); row=np.array([pp[a,b] for a,b,c in on_ring]); col=on_ring[:,2]
    # An actual local occupation read of a weak pair on adjacent addresses.
    # No pair translation label enters this position pointer.
    adjacent=[pp[tuple(sorted((i,(i+1)%n)))] for i in range(n)]
    pair_x=B[adjacent,:]
    rail_energies=[E,1-np.cos(angle),2*HOPS*(1-np.cos(angle))]
    support_names=["bound_pair","colour_reference","moving_support"]

    def survey(X,ev,dwell):
        source_clock=hand(dwell,rng)
        observer_clock=hand(dwell,rng)
        elo,mid,ehi=observer_clock["elapsed_interval"]
        assert min(source_clock["elapsed_interval"][2],ehi) >= max(source_clock["elapsed_interval"][0],elo)
        reading=[]
        for j in signed:
            bands=np.array([(j-1)%n,(j+1)%n]); example=[]
            for t in (0,dwell):
                psi=X[:,bands]@np.exp(-1j*t*(ev[bands]-sum(ev[bands])/2))/sqrt(2)
                P=abs(psi)**2
                assert P.sum()<1+1e-12
                probability=np.r_[P,max(0.,1-P.sum())]
                sample=rng.multinomial(SURVEY,probability/probability.sum())[:-1]
                z=np.exp(2j*angle)@sample/SURVEY
                example.append((z,sample.tolist()))
            z0,z1=[z for z,_ in example]
            assert min(abs(z0),abs(z1))>.47
            phase=float(np.angle(z1*z0.conjugate()))
            err=sum(asin(sqrt(2)*COMPONENT_ERROR/abs(z)) for z in (z0,z1))
            assert abs(phase)+err<pi
            # Clocked displacement of the observed density fringe. These are
            # supplied annular survey units, not native spacetime distances.
            vals=[z*n/(4*pi*t) for z in (phase-err,phase+err) for t in (elo,ehi)]
            v=phase*n/(4*pi*mid)
            reading.append({"phase_bin_signed":int(j),"spatial_counts_start_and_stop":[data for _,data in example],
                            "velocity_in_survey_position_units_per_exchange":[min(vals),v,max(vals)]})
        plus=next(r for r in reading if r["phase_bin_signed"]==1)["velocity_in_survey_position_units_per_exchange"]
        minus=next(r for r in reading if r["phase_bin_signed"]==-1)["velocity_in_survey_position_units_per_exchange"]
        scale=np.asarray([(plus[0]-minus[2])/2,(plus[1]-minus[1])/2,(plus[2]-minus[0])/2])
        assert scale[0]>0
        for r in reading:
            l,c,h=r["velocity_in_survey_position_units_per_exchange"]
            choices=[v/j for v in (l,h) for j in scale[[0,2]]]
            r["velocity_calibrated_momentum_proxy"]=np.array([min(choices),c/scale[1],max(choices)])
        # Restore the Fourier output order 0,1,... rather than signed sort.
        output=sorted(reading,key=lambda x:x["phase_bin_signed"]%n)
        return {"booked_duration_in_exchange_units":dwell,"source_clock":source_clock,"viewing_clock":observer_clock,
                "axis_scale_from_opposed_unit_launches":scale.tolist(),
                "measured": [{**r,"velocity_calibrated_momentum_proxy":r["velocity_calibrated_momentum_proxy"].tolist()} for r in output]}

    calib=[survey(X,g,d) for X,g,d in zip((pair_x,W,W),rail_energies,(48.,1.5,2.),strict=True)]
    proxy=[np.asarray([v["velocity_calibrated_momentum_proxy"] for v in r["measured"]]) for r in calib]

    def rotate(a):
        out=[a]
        for _ in range(1,n):out.append(T@out[-1])
        return np.asarray(out)

    def full(a,k):
        return np.exp(1j*k*ids[:,None])*rotate(a)/sqrt(n)

    def detect(a,J,k):
        # Resolve the support's Fourier bins independently and then split the
        # remaining material channels into a bound pair and colour stock.
        M=np.fft.fft(full(a,k),axis=0)/sqrt(n)
        rates=np.empty((n,n,n)); all_cyclic=np.empty((n,n))
        for q,v in enumerate(M):
            z=np.zeros((len(sites),n),complex);z[row,col]=v[keep]
            rates[:,:,q]=abs(B.conj().T@z@W.conj())**2
            vv=np.fft.ifft(rotate(v),axis=0)
            all_cyclic[:,q]=np.sum(abs(vv)**2,axis=1)
        a,b,c=ids[:,None,None],ids[None,:,None],ids[None,None,:]
        assert rates[(a+b+c)%n!=J%n].sum()<1e-19
        assert all_cyclic[(ids[:,None]+ids[None,:])%n!=J%n].sum()<1e-19
        probability=np.r_[rates.ravel(),max(0.,1-rates.sum())]
        counts=rng.multinomial(JOINT,probability/probability.sum()); data=counts[:-1].reshape(n,n,n)
        whole=rng.multinomial(JOINT,all_cyclic.ravel()/all_cyclic.sum()).reshape(n,n)
        assert whole[(ids[:,None]+ids[None,:])%n!=J%n].sum()==0
        i,j,l=proxy
        A=i[:,None,None,:]+j[None,:,None,:]+l[None,None,:,:]
        n0,n1=proxy[0][0],proxy[2][0]
        want=proxy[1][J%n]+n0+n1
        fail=(A[:,:,:,2]<want[0]-TOLERANCE)|(A[:,:,:,0]>want[2]+TOLERANCE)
        both=(a!=n//2)&(b!=n//2)&(c!=n//2)
        diff=signed[:,None,None]+signed[None,:,None]+signed[None,None,:]-J
        low=(abs(signed[:,None,None])<=2)&(abs(signed[None,:,None])<=2)&(abs(signed[None,None,:])<=2)
        return {"joint_pair_colour_support_receipts": [[int(i),int(j),int(l),int(data[i,j,l])] for i,j,l in np.argwhere(data>0)],
                "whole_material_and_support_receipts":whole.tolist(),
                "any_fragment_outside_bound_detector_counts":int(counts[-1]),
                "signed_additive_failures_excluding_all_Nyquists":int(data[(diff!=0)&both].sum()),
                "motion_calibration_detected_failures_with_0p1_bin_allowance":int(data[fail].sum()),
                "nonpostselected_low_mode_intact_joint_count":int(data[low].sum()),
                "low_mode_motion_failures":int(data[fail&low].sum()),
                "support_nonzero_joint_intact_counts":int(data[:,:,1:].sum()),
                "input_motion_sum_reference_interval":want.tolist()}

    runs=[]
    preopened=None
    for J in (1,-1,2):
        k=2*pi*J/n
        start=np.zeros(dims,complex); start[keep]=B[row,0]*W[col,J%n]
        source_acceptance=float(np.vdot(start,start).real)
        start/=sqrt(source_acceptance)
        np.testing.assert_allclose(T@start,np.exp(-1j*k)*start,atol=1e-12)
        src=detect(start,J,k)
        R=H+HOPS*(2*eye(dims,format='csr')-np.exp(1j*k)*T-np.exp(-1j*k)*Ti)
        t=n/2+2
        term=[]
        for label,ramp in (("closed",(0,)),("sudden",(1,)),("stepped",tuple(np.arange(1,9)/8)+(1,)*8)):
            state=start.copy(); work=0.; last=0.
            for g in ramp:
                work+=(g-last)*np.vdot(state,V@state).real
                state=expm_multiply(-1j*t/len(ramp)*(R+g*V),state)
                last=g
            assert abs(np.vdot(state,(R+last*V)@state)-np.vdot(start,R@start)-work)<5e-10
            term.append({"control":label,"registered_switching_work_model":work,**detect(state,J,k)})
        assert term[0]["support_nonzero_joint_intact_counts"]==0
        runs.append({"initial_colour_bin":J,"initial_support_bin":0,"initial_bound_pair_bin":0,
                     "admission_probability_due_to_exclusion":source_acceptance,"source":src,"ends":term})
        if J==1:
            # Prepare a smooth depletion at the mounting location, and start
            # the held interval with V already on. V has exactly zero action
            # on this input. The associated support and stock spectra instead
            # have widths measured on a fresh source bank below.
            mask=(1-np.cos(2*pi*(ids-u)/n))/2
            safe=start.copy()
            safe[keep]*=np.prod(mask[on_ring],axis=1)
            safe/=np.linalg.norm(safe)
            assert np.linalg.norm(V@safe)<1e-14
            preopened={"joint_bin":J,"side_contact_energy_at_launch":0.,"source":detect(safe,J,k),"ends":[]}
            for label,g in (("side_contact_held_out",0),("side_contact_already_open",1)):
                operator=R+g*V
                out=expm_multiply(-1j*t*operator,safe)
                assert abs(np.vdot(out,operator@out)-np.vdot(safe,operator@safe))<5e-10
                preopened["ends"].append({"control":label,**detect(out,J,k)})
    return {"birth":p["birth"],"ring_ports":n,"side_link":e[0],"displacement_calibrations":dict(zip(support_names,calib,strict=True)),
            "released_low_mode_comparisons":runs,"already_open_no_switch_experiment":preopened}


def run():
    raw=BASE.read_bytes(); r=json.loads(raw); rng=np.random.default_rng(202612030921)
    return {"scope":"Controlled low-bin matter and mobile contact tests on two Level 13 circuit charts. Spatial detector records track a supplied annular laboratory coordinate. This coordinate, the support and the energy clock are not a native observer spacetime.",
            "geometry_input_sha256":sha256(raw).hexdigest(),"survey_shots":SURVEY,"joint_shots":JOINT,
            "predeclared_ledger_tolerance_in_calibration_bins":TOLERANCE,
            "runs":[select_ring(p,rng) for p in r["panels"]]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("--verify",action="store_true")
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if ap.parse_args().verify:
        assert data==OUT.read_text()
        print("Verified independent displacement surveys and untrimmed low-mode recoil ledgers.")
    else:
        OUT.write_text(data)
