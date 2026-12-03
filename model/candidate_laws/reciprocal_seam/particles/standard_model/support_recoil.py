"""Independent material and support recoil on the registered bound-pair circuits."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, factorial, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS
from .bound_pair_collision import bound_modes, graph_h, three_states


BASE = Path(__file__).with_name("bound-pair-collision.json")
OUT = Path(__file__).with_name("support-recoil.json")
SHOTS = 1 << 21
HOPS = .35
RADIUS = sqrt(log(2*65536/.01)/(2*SHOTS))
FORCE_SHOTS = 1 << 25


def draw(p,rng):
    v=np.maximum(np.array(p),0.)
    return rng.multinomial(SHOTS,v.ravel()/v.sum()).reshape(v.shape)


def fixed_contact_balance(H,V,T,init,loc,idx,side,L,n,rng):
    """Compare the fixed side's four independent phase probes with the ring read."""
    size=len(init)
    a,b=side,n
    placement=np.array(loc)
    contrast=np.any(placement==a,axis=1)^np.any(placement==b,axis=1)
    where=[]; sign=[]
    for word in loc:
        x,y,z=(b if r==a else a if r==b else r for r in word)
        where.append(idx[min(x,y),max(x,y),z]); sign.append(1 if x<y else -1)
    S=coo_matrix((sign,(where,np.arange(size))),shape=(size,)*2).tocsr()
    Z=1-2*contrast.astype(int)
    native=8*coo_matrix((contrast.astype(int),(np.arange(size),np.arange(size))),shape=(size,)*2).tocsr()+(eye(size,format="csr")-S)/2
    assert (V-native).nnz==0
    h=H+V
    peak=float(np.max(np.asarray(abs(h).sum(axis=1))))
    I=eye(size,format="csr")
    evolution=h-peak/2*I
    inv=T.T.tocsr()
    coefficients=np.array([.5,-.5,4.,-4.])
    points,w=np.polynomial.legendre.leggauss(16)
    # For the finite positive Hamiltonian, shifting by peak/2 bounds the
    # norm of a commutator by peak. A degree-31 Taylor test about each grid
    # midpoint bounds the composite Gaussian integration error below.
    pieces=ceil(L/.25)
    dt=L/pieces
    quadrature=2*L*18*(peak*dt/2)**32/factorial(32)
    while quadrature>1e-7:
        pieces*=2; dt=L/pieces
        quadrature=2*L*18*(peak*dt/2)**32/factorial(32)
    initial_P=float(np.vdot(init,inv@init).imag)
    previous=0.; v=init.copy(); data=[]; exact=0.; measured=0.; variance=0.
    separated_terms=np.zeros(2)
    for i in range(pieces):
        for node,weight in zip(points,w,strict=True):
            t=i*dt+(node+1)*dt/2; w_i=weight*dt/2
            v=expm_multiply(-1j*(t-previous)*evolution,v); previous=t
            forward,reverse=T@v,inv@v
            x=np.real([np.vdot(v,S@forward),np.vdot(v,S@reverse),np.vdot(v,Z*forward),np.vdot(v,Z*reverse)])
            Pv=(reverse-forward)/(2j)
            check=(np.vdot(v,V@Pv)-np.vdot(Pv,V@v))*1j
            assert abs(check-float(coefficients@x))<2e-11
            rec=rng.binomial(FORCE_SHOTS,np.clip((1+x)/2,0,1))
            exact+=w_i*float(coefficients@x)
            measured+=w_i*float(coefficients@(2*rec/FORCE_SHOTS-1))
            separated_terms+=w_i*np.array([rec[0]-rec[1],8*(rec[2]-rec[3])])/FORCE_SHOTS
            variance+=w_i**2*float(coefficients@coefficients)
            data.append([t,w_i,*rec.tolist()])
    v=expm_multiply(-1j*(L-previous)*evolution,v)
    np.testing.assert_allclose(v,expm_multiply(-1j*L*evolution,init),atol=1e-10)
    final_P=float(np.vdot(v,inv@v).imag)
    assert abs(final_P-initial_P-exact)<quadrature+2e-10
    boundary_count=rng.binomial(FORCE_SHOTS,np.clip((1+np.asarray([initial_P,final_P]))/2,0,1))
    delta=2*int(boundary_count[1]-boundary_count[0])/FORCE_SHOTS
    int_error=sqrt(2*log(20000)*variance/FORCE_SHOTS)+quadrature
    diff_error=sqrt(4*log(20000)/FORCE_SHOTS)
    assert abs(delta-measured)<int_error+diff_error
    assert abs(delta)>10*(int_error+diff_error)
    intervention=[]
    for label,term in (("exchange_only",(I-S)/2),("contrast_only",native-(I-S)/2)):
        g=H+term
        wv=expm_multiply(-1j*L*g,init)
        p_end=float(np.vdot(wv,inv@wv).imag)
        br=int(rng.binomial(FORCE_SHOTS,np.clip((1+p_end)/2,0,1)))
        new_delta=2*(br-int(boundary_count[0]))/FORCE_SHOTS
        assert abs(new_delta-(p_end-initial_P))<diff_error
        leaves=float(np.sum(abs(wv[np.any(placement==n,axis=1)])**2))
        if label=="contrast_only":
            assert leaves<1e-16
        intervention.append({"isolated_side_term":label,"final_guide_bright":br,
                             "guide_change_count_interval":[new_delta-diff_error,new_delta+diff_error],
                             "off_ring_probability":leaves})
    return {"measured_sine_guide_change":delta,"direct_detector_interval":[delta-diff_error,delta+diff_error],
            "independent_integrated_contact_pointer":measured,"integrated_pointer_interval":[measured-int_error,measured+int_error],
            "integrated_exchange_then_contrast_from_sampled_pointers":separated_terms.tolist(),
            "independent_term_interventions":intervention,
            "fixed_no_detector_packed_off_ring_probability":float(np.sum(abs(v[np.any(placement==n,axis=1)])**2)),
            "gaussian_integration_error_bound":quadrature,"shots_per_force_acquisition":FORCE_SHOTS,
            "start_and_end_guide_pointer_bright_counts":boundary_count.tolist(),
            "time_weight_and_bright_counts_ST_STinv_ZT_ZTinv":data,
            "scope":"Independent local-contact controlled-order comparisons close the fixed contact contribution to the sine of the guide shift. This is a generalized force on an apparatus variable, not mechanical momentum and not the measurement of a recoil of the immobile native support."}


def replay(p,rng):
    coords=[tuple(x) for x in p["ring_material_ports"]]
    stub=tuple(p["opened_side_port"])
    native={frozenset(e) for e in CELL_SEAMS}
    n=len(coords)
    paths=[(i,(i+1)%n) for i in range(n)]
    assert len(p["restored_native_contacts"])==1
    ends=[tuple(i) for i in p["restored_native_contacts"][0]]
    assert stub in ends
    mount=coords.index(next(x for x in ends if x!=stub))
    paths_open=paths+[(mount,n)]
    loc,idx=three_states(n+1,list(combinations(range(n+1),2)))
    H=graph_h(loc,idx,paths)
    V=graph_h(loc,idx,paths_open)-H
    assert V.nnz>0
    sites,_,B=bound_modes(n)
    in_ring,_=three_states(n,sites)
    keep=np.array([idx[x] for x in in_ring]); ij={x:i for i,x in enumerate(sites)}
    arow=np.array([ij[a,b] for a,b,c in in_ring]); rcol=np.array([c for a,b,c in in_ring])
    locations=np.arange(n)
    signed=(locations+n//2)%n-n//2
    dims=len(loc)
    move=np.empty(dims,dtype=int); sign=np.empty(dims)
    for i,abc in enumerate(loc):
        a,b,c=((v+1)%n if v<n else n for v in abc)
        move[i]=idx[min(a,b),max(a,b),c]; sign[i]=1 if a<b else -1
    T=coo_matrix((sign,(move,np.arange(dims))),shape=(dims,)*2).tocsr()
    inv=T.T.tocsr()
    assert (H@T-T@H).nnz==0 and (V@T-T@V).nnz>0
    assert np.allclose(T@inv@np.ones(dims),np.ones(dims))
    physical_mounts=[i for i,(s,port) in enumerate(coords) if s==stub[0] and frozenset((port,stub[1])) in native]
    assert mount in physical_mounts and len(physical_mounts)<n

    def all_rotations(x):
        rows=np.empty((n,dims),dtype=complex); rows[0]=x
        for s in range(1,n): rows[s]=T@rows[s-1]
        np.testing.assert_allclose(T@rows[-1],x,atol=1e-12)
        return rows

    def lift(x,k):
        return all_rotations(x)*np.exp(1j*k*locations[:,None])/sqrt(n)

    def direct_H(lifted,coupling):
        # Check the rotating-frame reduction by acting on the entire original
        # coordinate register. This also tests the sign on the two recoil banks.
        rows=lifted.copy()
        for s in range(n):
            v=lifted[s]
            for _ in range(s): v=inv@v
            v=(H+coupling*V)@v
            for _ in range(s): v=T@v
            rows[s]=v
        return rows+HOPS*(2*lifted-np.roll(lifted,1,axis=0)-np.roll(lifted,-1,axis=0))

    no_nyquist=signed.copy(); no_nyquist[n//2]=0
    wraps=(signed[:,None]+signed[None,:])
    both_regular=(locations[:,None]!=n//2)&(locations[None,:]!=n//2)

    def measure(lifted,K):
        # The support is read by its own Fourier bank across position. The
        # material bank then independently interrogates its three-stock word.
        # Neither bank computes an outcome by subtracting the other outcome.
        after_support=np.fft.fft(lifted,axis=0)/sqrt(n)
        joint=np.empty((n,n)); intact=np.zeros((n,n))
        for q,w in enumerate(after_support):
            material=np.fft.ifft(all_rotations(w),axis=0)
            joint[:,q]=np.sum(abs(material)**2,axis=1)
            for j in np.flatnonzero(joint[:,q]>1e-23):
                f=material[j]
                z=np.zeros((len(sites),n),complex); z[arow,rcol]=f[keep]
                intact[j,q]=np.sum(abs(B.conj().T@z)**2)
        assert abs(joint.sum()-1)<2e-11 and np.max(intact-joint)<1e-12
        # Retain the other outcomes, rather than erase the collision breakup.
        remainder=np.maximum(joint-intact,0)
        full=draw(np.stack([intact,remainder]),rng)
        good,bad=full
        tot=good+bad
        actual_support=np.sum(abs(after_support)**2,axis=1)
        np.testing.assert_allclose(joint.sum(axis=0),actual_support,atol=1e-12)
        support_only=draw(actual_support,rng)
        # Independent support work pointer. Its contact term is the single
        # translation-observable energy, not the opposite of the material loss.
        shift_read=float(np.vdot(lifted,np.roll(lifted,1,axis=0)).real)
        energy=2*HOPS*(1-shift_read)
        bright=int(rng.binomial(SHOTS,min(1.,max(0.,(1+shift_read)/2))))
        measured=4*HOPS*(1-bright/SHOTS)
        assert abs(energy-measured)<4*HOPS*RADIUS
        assert abs(energy-2*HOPS*((1-np.cos(2*pi*locations/n))@actual_support))<1e-11
        folded=(locations[:,None]+locations[None,:])%n
        mismatch=int(tot[folded!=K%n].sum())
        assert mismatch==0
        return {"joint_intact_pair_counts_matter_by_support":good.tolist(),
                "joint_other_material_counts_matter_by_support":bad.tolist(),
                "separate_support_pointer_counts":support_only.tolist(),
                "support_energy_x_bright":bright,"support_energy_joint99_interval":[measured-4*HOPS*RADIUS, measured+4*HOPS*RADIUS],
                "material_mean_no_Nyquist":float(no_nyquist@tot.sum(axis=1)/SHOTS),
                "support_mean_no_Nyquist":float(no_nyquist@support_only/SHOTS),
                "support_nonzero_clicks":int(SHOTS-support_only[0]),
                "joint_nonzero_support_and_bound_pair":int(good[:,1:].sum()),
                "joint_bound_pair_acceptance":float(good.sum()/SHOTS),
                "cyclic_sum_failures":mismatch,
                "ordinary_signed_sum_failures_excluding_either_Nyquist":int(tot[(wraps!=K)&both_regular].sum()),
                "joint_either_Nyquist":int(tot[~both_regular].sum()),
                "measured_sine_moment_sum":float((np.sin(2*pi*locations/n)@tot.sum(axis=1)+np.sin(2*pi*locations/n)@tot.sum(axis=0))/SHOTS)}

    initial=B@np.exp(-1.8**2*(2*pi*signed/n)**2/4)
    initial/=np.linalg.norm(initial)
    panels=[]
    fixed=None
    for j in (2,3,-3):
        k=2*pi*j/n
        x=(locations-n//2+n//2)%n-n//2
        colour=np.where(abs(x)<=3,np.exp(-x**2/4.5+1j*k*x),0.)
        colour/=np.linalg.norm(colour)
        init=np.zeros(dims,complex); init[keep]=initial[arow]*colour[rcol]
        fourier=np.fft.ifft(all_rotations(init),axis=0)
        initial_receipt_chance=float(np.vdot(fourier[j],fourier[j]).real/np.vdot(init,init).real)
        assert initial_receipt_chance>.02
        init=fourier[j]/np.linalg.norm(fourier[j]); start=lift(init,k)
        assert np.max(abs(T@init-np.exp(-1j*k)*init))<1e-12
        ref_samples=measure(start,j)
        assert ref_samples["support_nonzero_clicks"]==0

        elapsed=n/2+2
        if j==3:
            fixed=fixed_contact_balance(H,V,T,init,loc,idx,mount,elapsed,n,rng)
        observed=[]
        for t,coupling in ((elapsed,0),(elapsed/2,1),(elapsed,1)):
            R=H+coupling*V+HOPS*(2*eye(dims,format='csr')-np.exp(1j*k)*T-np.exp(-1j*k)*inv)
            np.testing.assert_allclose(direct_H(start,coupling),lift(R@init,k),atol=1e-12)
            out=expm_multiply(-1j*t*R,init)
            assert abs(np.vdot(out,R@out)-np.vdot(init,R@init))<1e-10
            observed.append({"elapsed_exchange_units":t,"side_contact_open":bool(coupling),**measure(lift(out,k),j)})
        assert observed[0]["support_nonzero_clicks"]==0
        assert observed[-1]["support_nonzero_clicks"]>SHOTS/80
        assert observed[-1]["joint_nonzero_support_and_bound_pair"]>SHOTS/1000
        panels.append({"prepared_joint_translation_bin_signed":j,"comparison_eligibility":initial_receipt_chance,
                       "source":ref_samples,"receipts":observed})
    return {"ring_length":n,"source":p["birth"],"archived_side_port":stub,"actual_mount_placements_of_this_side_port":[coords[i] for i in physical_mounts],
            "phase_control_mount_placements":n,"fixed_contact_balance_at_signed_bin_3":fixed,"panel":panels}


def run():
    raw=BASE.read_bytes(); rng=np.random.default_rng(202612030733)
    return {"scope":"Added mobile contact register on two authenticated circuits. This global cyclic translation comparison is not a local v3 mechanical momentum. Counter terms are physically measured on the independent support register and are not computed as residuals.",
            "source_sha256":sha256(raw).hexdigest(),"copies_per_bank":SHOTS,"joint99_probability_radius":RADIUS,
            "support_head_hopping_per_exchange_unit":HOPS,"panels":[replay(p,rng) for p in json.loads(raw)["panels"]]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("--verify",action="store_true")
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if ap.parse_args().verify:
        assert OUT.read_text()==data
        print("Verified independent material and support recoil, including noncyclic wrap controls.")
    else:
        OUT.write_text(data)
