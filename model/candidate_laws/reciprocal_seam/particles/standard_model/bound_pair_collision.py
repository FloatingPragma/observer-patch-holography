"""Test an intact charged bound pair against a separately recoiling stock."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS
from ...openwave.row_02.compact_lepton_tag import SOURCE
from .composite_inertia import GUIDES, SHOTS, TIMES, guide_operator, ramsey
from .recoil_rest_inversion import invert, measure_momentum


OUT = Path(__file__).with_name("bound-pair-collision.json")
COPIES = 1 << 22
ENERGY_COPIES = 1 << 29
FAMILY = 65536
RATE_RADIUS = sqrt(log(2 * FAMILY / .01) / (2 * COPIES))
GAP_RADIUS = asin(sqrt(2)*sqrt(2*log(2*4096/.01)/SHOTS))/TIMES[-1]


def bound_modes(n):
    h, sites, orbits = guide_operator(n,2,True)
    vals, mode = [], []
    for j in range(n):
        k = 2*pi*j/n
        cols = []
        for path, sign in orbits:
            if abs(np.exp(1j*k*len(path))*sign-1) > 1e-8:
                continue
            v=np.zeros(len(sites),complex)
            for t,(idx,s) in enumerate(path):
                v[idx]=np.exp(1j*k*t)*s/sqrt(len(path))
            cols.append(v)
        b=np.asarray(cols).T
        e,u=np.linalg.eigh(b.conj().T@h@b)
        x=b@u[:,0]
        x*=np.conj(x[0])/abs(x[0])
        assert np.linalg.norm(h@x-e[0]*x)<1e-11 and e[1]-e[0]>12
        vals.append(e[0]); mode.append(x)
    modes=np.asarray(mode).T
    np.testing.assert_allclose(modes.conj().T@modes,np.eye(n),atol=4e-13)
    return sites,np.array(vals),modes


def three_states(n, sites):
    loc=[(a,b,c) for a,b in sites for c in range(n) if c not in (a,b)]
    return loc,{p:i for i,p in enumerate(loc)}


def graph_h(loc, index, edges):
    rows, cols, out = [], [], []
    for j,p in enumerate(loc):
        diag=0.
        for a,b in edges:
            u,v=a in p,b in p
            if not (u or v):
                continue
            diag+=.5+8*(u!=v)
            x,y,z=(b if r==a else a if r==b else r for r in p)
            rows.append(index[(min(x,y),max(x,y),z)]); cols.append(j)
            out.append(-.5 if x<y else .5)
        rows.append(j); cols.append(j); out.append(diag)
    h=coo_matrix((out,(rows,cols)),shape=(len(loc),)*2).tocsr()
    assert (h-h.T).nnz==0
    return h


def chase(guide,fixture,rng):
    route=[tuple(x) for x in guide["guide_coordinates"]]
    n=len(route)
    cells=fixture["cells"]
    gateways={frozenset(((cells[i]["offset"],a),(cells[j]["offset"],b))) for i,a,j,b in fixture["gateways"]}
    booked={frozenset((tuple(r[:2]),tuple(r[2:4]))):r for r in guide["contact_receipts_station_port_station_port_rank_q_p_decision"]}
    local={frozenset(e) for e in CELL_SEAMS}
    assert local=={frozenset(e) for e in fixture["local_edges"]}
    for a,b in zip(route,route[1:]+route[:1]):
        if a[0]==b[0]:
            assert frozenset((a[1],b[1])) in local
        else:
            assert frozenset((a,b)) in gateways and frozenset((a,b)) in booked
    sites,energy,B=bound_modes(n)
    loc,index=three_states(n,sites)
    pair_id={x:i for i,x in enumerate(sites)}
    col=np.array([c for a,b,c in loc]); row=np.array([pair_id[a,b] for a,b,c in loc]); a,b,_=np.asarray(loc).T
    edges={(i,(i+1)%n) for i in range(n)}
    chords={(i,j) for i,j in combinations(range(n),2) if route[i][0]==route[j][0] and
            frozenset((route[i][1],route[j][1])) in local and (i,j) not in edges and (j,i) not in edges}
    h=graph_h(loc,index,sorted(edges))
    side_options=sorted({(cell,p) for cell,_ in route for p in range(12) if (cell,p) not in route and
                         any(cell==s and frozenset((p,q)) in local for s,q in route)})
    stub=side_options[0]
    off={(i,n) for i,(s,p) in enumerate(route) if s==stub[0] and frozenset((p,stub[1])) in local}
    restored=chords|off
    loc_ext,idx_ext=three_states(n+1,list(combinations(range(n+1),2)))
    h_open=graph_h(loc_ext,idx_ext,sorted(edges|restored))
    keep=np.array([idx_ext[p] for p in loc])

    def permute(fn, places=loc, lookup=index):
        labels=[]; signs=[]
        for p in places:
            x,y,z=map(fn,p); labels.append(lookup[min(x,y),max(x,y),z]); signs.append(1 if x<y else -1)
        return np.array(labels),np.array(signs)

    shift,sgn=permute(lambda i:(i+1)%n)
    flip,fs=permute(lambda i:(1-i)%n)
    inverse=np.argsort(shift)
    def translated(v):
        return (sgn*v)[inverse]
    def reflected(v):
        out=np.zeros_like(v); out[flip]=fs*v; return out
    def shift_error(H, displacement, signs):
        return (H[np.ix_(displacement,displacement)].multiply(signs[:,None]).multiply(signs[None,:])-H).nnz
    assert shift_error(h,shift,sgn)==0
    shift_ext,sgn_ext=permute(lambda i:(i+1)%n if i<n else n,loc_ext,idx_ext)
    broken=shift_error(h_open,shift_ext,sgn_ext)
    assert broken>0

    # J readout is the exact compare-and-rotate pointer. The sum of squares
    # from this entire bank must agree before and after the ring collision.
    W=np.exp(2j*pi*np.arange(n)[:,None]*np.arange(n)/n)/sqrt(n)
    signed=(np.arange(n)+n//2)%n-n//2
    folded=(np.arange(n)[:,None]+np.arange(n))%n
    low=(abs(signed[:,None])<=3)&(abs(signed[None,:])<=3)
    def total(v):
        words=[v]
        for _ in range(n-1): words.append(translated(words[-1]))
        return np.sum(abs(np.fft.ifft(words,axis=0))**2,axis=1)
    def stage(v):
        screen=np.zeros((len(sites),n),complex)
        screen[row,col]=v
        return screen
    def read(v):
        screen=stage(v)
        fourier=screen@W.conj()
        joint=abs(B.conj().T@fourier)**2
        return joint, np.sum(abs(fourier)**2,axis=0)
    def counts(p):
        p=np.r_[p.ravel(),max(0.,1-p.sum())]
        return rng.multinomial(COPIES,p/p.sum()).tolist()
    def cross(v):
        return float(np.sum(abs(v[(b-a==1)|(b-a==n-1)])**2))
    def stats(p):
        return {"bound_pair_acceptance":float(p.sum()),"joint_low_bin_weight_at_most_3":float(p[low].sum()),
                "signed_pair_mean_modes":float(signed@p.sum(axis=1)/p.sum()),
                "signed_reference_mean_modes":float(signed@p.sum(axis=0)/p.sum()),
                "combined_Nyquist_weight":float((p[n//2,:].sum()+p[:,n//2].sum())/p.sum())}
    def ref_stats(p):
        raw=np.r_[p,max(0.,1-p.sum())]
        report=np.array(rng.multinomial(COPIES,raw/raw.sum()))
        r=report[:-1]; N=int(r.sum())
        no_nyquist=signed.copy(); no_nyquist[n//2]=0
        mean=float(no_nyquist@r/N)
        bounded_rate=sqrt(log(2*FAMILY/.01)/(2*N))
        radius=n*bounded_rate+(r[n//2]/N+bounded_rate)*n/2
        return {"reference_translation_counts_then_off_aperture":report.tolist(),
                "mean_excluding_Nyquist":mean,"signed_mean_with_Nyquist_and_joint99_allowance":[mean-radius,mean+radius]}
    def energy_read(s):
        # Fresh copies after a mode-insensitive yes/no read of the bound band.
        # The two phase comparisons do not resolve or use the momentum bins.
        amp=B.conj().T@s
        p=np.sum(abs(amp)**2,axis=1); p/=p.sum()
        d=energy-energy[0]
        dwell=4
        quadrature=np.array([p@np.sin(mult*dwell*d) for mult in (1,2)])
        y=rng.binomial(ENERGY_COPIES,(1+quadrature)/2)
        observed=(8*(2*y[0]/ENERGY_COPIES-1)-(2*y[1]/ENERGY_COPIES-1))/(6*dwell)
        remainder=dwell**4*max(d)**5/18
        radius=3*sqrt(log(2*FAMILY/.01)/(2*ENERGY_COPIES))/dwell+remainder
        assert abs(observed-float(p@d))<=radius
        return {"ramsey_sine_counts":y.tolist(),"dwell_pair":[dwell,2*dwell],
                "bound_channel_mean_energy_above_lowest_mode_99":[observed-radius,observed,observed+radius]}

    # Symmetric near-zero mean momentum. A point-localized adjacent pair
    # would populate all momenta and would not be a justified rest proxy.
    width=1.8
    pair=B@np.exp(-width**2*(2*pi*signed/n)**2/4)
    pair/=np.linalg.norm(pair)
    time=n/2+2
    panels=[]
    for launch in (2,3,4):
        dist=(np.arange(n)-n//2+n//2)%n-n//2
        ref=np.where(abs(dist)<=3,np.exp(-dist**2/4.5+2j*pi*launch*dist/n),0)
        ref/=np.linalg.norm(ref)
        vin=pair[row]*ref[col]; pre=np.linalg.norm(vin)
        vin/=pre
        vout=expm_multiply(-1j*time*h,vin)
        assert abs(np.linalg.norm(vout)-1)<1e-11
        assert abs(np.vdot(vout,h@vout)-np.vdot(vin,h@vin))<1e-10
        j0=total(vin); j1=total(vout)
        np.testing.assert_allclose(j0,j1,atol=5e-13)
        # Rule out a trivial support cutoff that otherwise hides factor changes.
        v_ext=np.zeros(len(loc_ext),complex); v_ext[keep]=vin
        v_open=expm_multiply(-1j*time*h_open,v_ext)[keep]
        j_open=total(v_open)
        side_probability=max(0.,1-j_open.sum())
        plus, r1=read(vout)
        minus, _=read(expm_multiply(-1j*time*h,reflected(vin)))
        rev=(-np.arange(n))%n
        np.testing.assert_allclose(plus[np.ix_(rev,rev)],minus,atol=3e-13)
        earlier, r0=read(vin)
        assert np.all(np.bincount(folded.ravel(), weights=plus.ravel(), minlength=n) <= j1+1e-12)
        # Tensor-separated rails supply the non-collision reference, initially
        # matching the full state after the source exclusion. No bank takes a
        # reported momentum from the requested launch setting.
        colour_e=1-np.cos(2*pi*np.arange(n)/n)
        rail=stage(vin)@W.conj()@np.diag(np.exp(-1j*time*colour_e))@W.T
        np.testing.assert_allclose(np.sum(abs(rail@W.conj())**2,axis=0),r0,atol=4e-14)
        receiver=[]
        for name,v in (("start",vin),("held_end",vout),("reversed_held_end",reflected(vout)),("side_open_held_end",v_open)):
            p,reference=read(v)
            observed=np.array(counts(p))
            table=observed[:-1].reshape(n,n)
            assert np.max(abs(table/COPIES-p))<RATE_RADIUS
            rates=stats(table/COPIES)
            receiver.append({"stage":name,"joint_bound_pair_mode_by_independent_reference_mode_counts":table.tolist(),
                "fragment_or_other_readout":int(observed[-1]),"adjacent_weak_load_weight":cross(v),
                "reference_bank_including_unbound_readouts":ref_stats(reference),
                "independent_bound_energy_clock":energy_read(stage(v)),**rates})
        assert np.all(np.sum(plus,axis=1)[1:7] > 1e-5)
        panels.append({"prepared_reference_centre_mode":launch,"held_exposure":time,
                       "initial_exclusion_acceptance":float(pre**2),"comparison":receiver,
                       "matched_separate_reference_rail_control":ref_stats(r0),
                       "exact_reference_mode_change_TV_including_unbound_inputs":float(abs(r1-r0).sum()/2),
                       "exact_total_shift_distribution_after":j1.tolist(),
                       "side_open_total_shift_distribution_after":j_open.tolist(),
                       "side_open_any_stock_off_ring":float(side_probability),
                       "side_open_total_variation_against_before":float((abs(j_open-j0).sum()+side_probability)/2),
                       "ordinary_signed_sum_change_mean_in_bound_channel":
                           stats(plus)["signed_pair_mean_modes"]+stats(plus)["signed_reference_mean_modes"]-
                           stats(earlier)["signed_pair_mean_modes"]-stats(earlier)["signed_reference_mean_modes"]})

    # Read the bound detector's independently booked clocks on accepted
    # modes. These are new counts and the reference recoil bank never sees them.
    modes=[]
    for j in range(1,7):
        K=2*pi*j/n
        e,xy=ramsey(energy[j]-energy[0],rng)
        assert abs(e-energy[j]+energy[0])<GAP_RADIUS
        modes.append({"momentum_index":j,"kinetic_energy_interval":[e-GAP_RADIUS,e+GAP_RADIUS],
                      "translation":measure_momentum(K,rng),"energy_xy_counts":xy})
    fit=invert(modes,"translation")
    assert not fit["held_tests"][-1]["covers_training_c_squared"]
    extended=route+[stub]
    return {"birth":guide["birth"],"ring_material_ports":route,"opened_side_port":stub,
            "strict_archived_contacts_implemented_as_homogeneous_collisions_in_this_added_apparatus":
                [r for r in booked.values() if r[-1]==1],
            "restored_native_contacts":[[extended[i],extended[j]] for i,j in sorted(restored)],
            "discrete_shift_collision_exactly_conserved":True,"shift_defects_when_side_open":broken,
            "assay_bound_pair_gap_by_momentum":(energy-energy[0]).tolist(),"recoil_collision_panels":panels,
            "independent_phase_clock_modes":modes,"freely_fit_mass_shell_using_ring_modes_only":fit}


def run():
    raw=GUIDES.read_bytes(); guides=json.loads(raw)["two_booked_guides"]
    src=SOURCE.read_bytes(); fixtures=json.loads(src)["measurements"]
    rng=np.random.default_rng(202612030771)
    return {"scope":"Commissioned three-stock recoil, with the weak singlet bound-band and a separate colour reference in one joint receiver. Supports are real Level 13 material charts. A ring shift is not a calibrated 3D mechanical momentum. This is not an unchanged-v3 terminal read.",
            "guide_sha256":sha256(raw).hexdigest(),"fixture_sha256":sha256(src).hexdigest(),
            "joint_copies":COPIES,"energy_cohorts_per_quadrature":ENERGY_COPIES,
            "cell_probability_joint99_radius":RATE_RADIUS,
            "panels":[chase(g,f["fixture"],rng) for g,f in zip(guides,fixtures,strict=True)]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("--verify",action="store_true")
    encoded=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if p.parse_args().verify:
        assert encoded==OUT.read_text()
        print("Verified both bound-pair collisions, matched reference recoil and held energy comparisons.")
    else:
        OUT.write_text(encoded)
