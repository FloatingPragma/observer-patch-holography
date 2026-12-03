"""Join tagged localization, loop phase, energy, and recoil on matched releases."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP
from .released_pair_echo import BASE, SURVEY, load_geometry


OUT = Path(__file__).with_name("matched-tag-observables.json")
SHOTS = 1 << 23
CLOCK_SHOTS = 1 << 29
BETA = .08
STEP = .006
TEMP_SHOTS = 1 << 29
SIDE_TERMS = tuple(tuple(sorted(e)) for e in CELL_SEAMS)


def operator(words, edges):
    """Literal two-label swaps with vacancies. Both weak flavours have load one."""
    index = {w:i for i,w in enumerate(words)}
    assert LOADS[WEAK_UP]==LOADS[WEAK_DOWN]==1
    h = np.zeros((len(words),len(words)))
    pos = np.asarray(words)
    ix = np.arange(len(words))
    terms = []
    for a,b in edges:
        w = np.where(pos==a,b,np.where(pos==b,a,pos))
        mapped = np.array([index[tuple(r)] for r in w])
        mismatch = (pos==a).any(axis=1) ^ (pos==b).any(axis=1)
        assert np.array_equal(mapped[mapped],ix)
        terms.append((mapped,mismatch))
        h[ix,ix]+=.5 + 8*mismatch
        h[mapped,ix]-=.5
    assert np.array_equal(h,h.T) and np.array_equal(2*h,np.rint(2*h))
    return h,terms


def select_loops(anchor, forbidden):
    """Enclose, enlarge, bypass and reverse on the actual icosahedral cell."""
    native = set(SIDE_TERMS)
    faces = [x for x in combinations(range(12),3) if all(e in native for e in combinations(x,2))]
    ok = set(range(12))-set(forbidden)
    assert anchor in ok
    for f in faces:
        if anchor not in f or not set(f)<=ok:
            continue
        b,c = sorted(set(f)-{anchor})
        for g in faces:
            if not {b,c}<=set(g) or not set(g)<=ok or f==g:
                continue
            d = next(iter(set(g)-{b,c}))
            for q in faces:
                if anchor in q and b not in q and set(q)<=ok:
                    x,y = sorted(set(q)-{anchor})
                    return (anchor,b), [[anchor,b,c,anchor],[anchor,b,d,c,anchor],
                                        [anchor,x,y,anchor],[anchor,c,b,anchor]]
    return None


def loop_bank(spec, rng):
    marked,loops = spec
    results = {}
    for name,phase in (("native_isolated_swap",0.),("inserted_meter_phase_control",pi/2)):
        out=[]
        for path in loops:
            v = np.eye(12,dtype=complex)[:,path[0]]
            for a,b in zip(path,path[1:]):
                assert tuple(sorted((a,b))) in SIDE_TERMS
                phi = phase if (a,b)==marked else -phase if (b,a)==marked else 0.
                # The odd exchange term sets the pi dwell. Equal diagonal
                # load phases cancel against the declared idle phase.
                act = expm(-1j*pi*np.array([[8.5,-.5*np.exp(-1j*phi)],[-.5*np.exp(1j*phi),8.5]]))
                v[[a,b]]=act@v[[a,b]]
            z = v[path[0]]
            assert abs(abs(z)-1)<1e-12
            clicks=rng.binomial(SHOTS,np.clip((1+np.array([z.real,z.imag]))/2,0,1))
            out.append(clicks.tolist())
        results[name]=out
    assert all(x[0]==SHOTS for x in results["native_isolated_swap"])
    c=results["inserted_meter_phase_control"]
    assert [x[1] for x in c[:2]]==[SHOTS,SHOTS] and c[3][1]==0 and c[2][0]==SHOTS
    return {"loop_paths":loops,"meter_injected_oriented_edge":marked,"X_Y_clicks":results}


def phase_energy(spectrum, weights, rng):
    assert abs(weights.sum()-1)<1e-10
    coeff=np.array([1.5,-.3,1/30])
    multipliers=np.arange(1,4)
    truth=np.sin(STEP*multipliers[:,None]*spectrum)@weights
    counts=rng.binomial(CLOCK_SHOTS,np.clip((1+truth)/2,0,1))
    mean=float(coeff@(2*counts/CLOCK_SHOTS-1)/STEP)
    radius=float(2*np.sum(abs(coeff))*sqrt(log(2*16384/.01)/(2*CLOCK_SHOTS))/STEP)
    radius+=float(np.sum(abs(coeff)*multipliers**7)*STEP**6*max(abs(spectrum))**7/factorial(7))
    assert abs(mean-float(spectrum@weights))<=radius
    return {"sine_bright_counts":counts.tolist(),"exposures":(STEP*multipliers).tolist(),
            "energy_interval_against_idle":[mean-radius,mean,mean+radius]}


def compare_energy(active, reference):
    a,b = (x["energy_interval_against_idle"] for x in (active,reference))
    return [a[0]-b[2],a[1]-b[1],a[2]-b[0]]


def entropy_control(e, weights, rng):
    # A projective energy measurement reads only the level, not a basis
    # inside a degenerate level. Include its multiplicity in lifted entropy.
    cuts=np.r_[0,np.flatnonzero(np.diff(e)>1e-10)+1,len(e)]
    kdeg=np.diff(cuts)
    energy=e[cuts[:-1]]
    q=np.exp(-BETA*e);q/=q.sum()
    prob0=np.add.reduceat(q,cuts[:-1])
    prob1=np.add.reduceat(weights,cuts[:-1])
    # Independent two-band calibration uses the Gibbs odds normalized by
    # multiplicity. The energy gap used by the thermometer is supplied.
    c=np.array([0,len(energy)-1])
    cal=rng.multinomial(TEMP_SHOTS,np.r_[prob0[c],1-prob0[c].sum()])
    beta=float(log((cal[0]/kdeg[0])/(cal[1]/kdeg[-1]))/(energy[-1]-energy[0]))
    ref=rng.multinomial(SHOTS,prob0/prob0.sum())
    signal=rng.multinomial(SHOTS,prob1/prob1.sum())
    assert min(ref)>0 and abs(beta-BETA)<.001
    p,r=signal/SHOTS,ref/SHOTS
    active=p>0
    ds=float(-p[active]@np.log(p[active]/kdeg[active])+r@np.log(r/kdeg))
    dr=float(p[active]@np.log(p[active]/r[active]))
    eta=(ds+dr)/beta
    delta=float(e@(weights-q))
    assert abs(delta-eta)<.1
    return {"two_level_temperature_counts_low_high_other":cal.tolist(),"beta_from_calibrated_two_level_gap":beta,
            "calibrated_gap":float(energy[-1]-energy[0]),"line_multiplicities":kdeg.tolist(),
            "reference_then_excited_line_histograms":[ref.tolist(),signal.tolist()],
            "dephased_level_entropy_difference_nats":ds,"relative_entropy_nats":dr,
            "inferred_energy_relative_to_gibbs_reference":eta,
            "independent_reference_phase_energy":phase_energy(e,q,rng)}


def experiment(panel, survey, rng):
    n,route,stub,edges,stations=load_geometry(panel,survey)
    mounts=route+[stub]
    words=[(a,b) for a in range(n+1) for b in range(n+1) if a!=b]
    aa,bb=np.asarray(words).T
    bank=np.exp(-2j*pi*np.arange(n)[:,None]*np.arange(n)/n)/sqrt(n)
    report=np.sin(2*pi*np.arange(n)/n)
    report=np.r_[report,0.]
    startstation=panel["birth"]["source_offset"]
    # Pre-book probes only on cells with a triangle, enlargement and bypass
    # whose other vertices are vacant during the release.
    eligible={}
    for i,(s,p) in enumerate(route):
        other={q for t,q in mounts if t==s and q!=p}
        spec=select_loops(p,other)
        if spec is not None:
            eligible[i]=spec
    src=next(i for i in eligible if route[i][0]==startstation)
    travelling=[i for i in eligible if route[i][0]!=startstation and (i-src)%n in range(n//4,n//2)]
    recv=min(travelling,key=lambda i:abs((i-src)%n-n/3))
    cut=(src+n//6)%n
    target=np.flatnonzero(aa==recv)
    reference_site=(src+n//2)%n
    def prep(centre,gradient):
        dx=(np.arange(n)-centre+n//2)%n-n//2
        psi=np.where(abs(dx)<=1,np.exp(-dx**2/2+1j*gradient*dx),0.)
        return np.r_[psi/np.linalg.norm(psi),0.]
    weak=prep(src,pi/2)
    colour=prep(reference_site,0.)
    start=weak[aa]*colour[bb]
    assert abs(np.linalg.norm(start)-1)<1e-12
    # A complete circuit time at the one-stock guide's maximum group speed
    # gives both possible arcs time to contribute in each intervention.
    dwell=n+2
    short_dwell=n//2+2

    def count_recoil(vec):
        grid=np.zeros((n+1,n+1),complex);grid[aa,bb]=vec
        modes=np.c_[grid[:,:n]@bank.T,grid[:,n]]
        table=abs(modes)**2
        return rng.multinomial(SHOTS,table.ravel()/table.sum()).reshape(table.shape)

    def sample_colour(v):
        p=abs(np.r_[bank@v[:n],v[n]])**2
        return rng.multinomial(SHOTS,p/p.sum())

    def bond_read(v, terms):
        copies=1<<27
        row=[]
        for mapped,contrast in terms:
            a=float(np.sum(abs(v[contrast])**2))
            b=(1-float(np.vdot(v,v[mapped]).real))/2
            row.append(rng.binomial(copies,np.clip([a,b],0,1)))
        row=np.array(row)
        return {"shots_per_effect":copies,"load_difference_then_odd_exchange":row.tolist(),
                "energy_above_vacancy":float(np.sum(row@np.array([8,1]))/copies)}

    results=[]
    equal_input_reference=[]
    for name,links in (
        ("held_cycle",edges[:-1]),
        ("same_cycle_open_side",edges),
        ("redirected_open_side",[e for e in edges if e!=(cut,(cut+1)%n)]),
    ):
        h,terms=operator(words,links)
        same_route,_=operator([(a,) for a in range(n+1)],links)
        en0,u0=eigh(same_route)
        colour_baseline=phase_energy(en0,abs(u0.T@colour)**2,rng)
        eig,V=eigh(h)
        amp=V.T@start
        end=V@(np.exp(-1j*dwell*eig)*amp)
        np.testing.assert_allclose(end,expm_multiply(-1j*dwell*csr_matrix(h),start),atol=2e-10)
        short=V@(np.exp(-1j*short_dwell*eig)*amp)
        short_receipt=count_recoil(short)
        equal_input_reference.append(float(np.vdot(start,h@start).real))
        conditional=np.zeros_like(end);conditional[target]=end[target]
        absorption=float(np.linalg.norm(conditional)**2)
        assert absorption>1e-10,(n,name,absorption)
        conditional/=sqrt(absorption)
        w0,w1 = abs(amp)**2,abs(V.T@conditional)**2
        np.testing.assert_allclose(abs(V.T@end)**2,w0,atol=1e-12)
        first,last=count_recoil(start),count_recoil(end)
        no_collision=sample_colour(expm_multiply(-1j*dwell*csr_matrix(same_route),colour))
        first_solo=sample_colour(colour)
        # Same-trial custody and reference recoil are compatible effects on
        # distinct registers. The orbital Hamiltonian is identity on the tag.
        de=last[recv]
        yes=[rng.binomial(de,p).tolist() for p in (1.,0.,.5)]
        dmean=float(report@(last.sum(axis=0)-first.sum(axis=0)-no_collision+first_solo)/SHOTS)
        err=4*sqrt(2*log(2*16384/.01)/SHOTS)
        spectra=[phase_energy(eig,p,rng) for p in (w0,abs(V.T@end)**2,w1)]
        bonds=[bond_read(v,terms) for v in (start,conditional)]
        for a,b in zip(spectra[::2],bonds,strict=True):
            lo,_,hi=a["energy_interval_against_idle"]
            assert lo<=b["energy_above_vacancy"]<=hi
        therm=entropy_control(eig,w1,rng)
        direct=spectra[2]["energy_interval_against_idle"][1]-therm["independent_reference_phase_energy"]["energy_interval_against_idle"][1]
        assert abs(direct-therm["inferred_energy_relative_to_gibbs_reference"])<.2
        # Local detection and all tag-conditioned recoil counts are blind to
        # a stock-number energy offset. A cross-sector phase reference is not.
        shifted=V@(np.exp(-1j*dwell*(eig+2))*amp)
        np.testing.assert_allclose(shifted,np.exp(-2j*dwell)*end,atol=2e-12)
        q0=np.exp(-BETA*eig);q2=np.exp(-BETA*(eig+2))
        np.testing.assert_allclose(q0/q0.sum(),q2/q2.sum(),atol=1e-14)
        offset_read=phase_energy(eig+2,w0,rng)
        results.append({"contact_menu":name,
                        "all_joint_weak_port_and_colour_modes_then_stub_start_end":[first.tolist(),last.tolist()],
                        "short_clock_joint_weak_port_and_colour_modes_then_stub":short_receipt.tolist(),
                        "receiver_original_reversed_replacement_tag_yes_by_colour_mode":yes,
                        "colour_alone_mode_counts_start_end":[first_solo.tolist(),no_collision.tolist()],
                        "relative_reference_recoil_in_sine_guide_units":[dmean-err,dmean,dmean+err],
                        "energy_phase_start_end_without_localization_end_after_projection":spectra,
                        "energy_phase_colour_only_matched_route":colour_baseline,
                        "observer_excess_weighing_against_matched_colour_only":
                            [compare_energy(a,colour_baseline) for a in spectra],
                        "change_between_conditional_and_unfiltered_terminal_readings":
                            compare_energy(spectra[2],spectra[1]),
                        "energy_bond_started_then_after_receiver_projection":bonds,
                        "conditioned_gibbs_record_energy":therm,
                        "vacuum_relative_phase_with_plus_two_weak_stock_offset":offset_read,
                        "local_loop_meter_after_matched_terminal_capture":loop_bank(eligible[recv],rng)})
    np.testing.assert_allclose(equal_input_reference,equal_input_reference[0],atol=1e-12)
    return {"birth":panel["birth"],"native_cycle_ports":route,"reserved_open_stub":stub,
            "source_and_receiver_ports":[src,recv],"reference_initial_port":reference_site,
            "isolated_retained_partner_available_as_tag_reference":panel["birth"]["partner_offset"],
            "removed_route_seam_in_redirected_control":[cut,(cut+1)%n],
            "clock_exposure":dwell,"short_clock_exposure":short_dwell,
            "source_loop_meter":loop_bank(eligible[src],rng),"arms":results}


def run():
    a,b=BASE.read_bytes(),SURVEY.read_bytes()
    survey=json.loads(b)
    assert survey["collision_input_sha256"]==sha256(a).hexdigest()
    rng=np.random.default_rng(202612031554)
    return {"scope":"Fresh Level 13 controlled bench. One weak stock with a supplied isolated partner tag, and a colour reference, on booked vacancy guides. No passive native winding, physical recoil or proper clock assumed.",
            "geometry_and_calibration_sha256":[sha256(a).hexdigest(),sha256(b).hexdigest()],
            "localization_loop_and_line_bank_shots":SHOTS,"clock_bank_shots":CLOCK_SHOTS,
            "temperature_bank_shots":TEMP_SHOTS,"prepared_reference_beta_in_exchange_units":BETA,
            "panels":[experiment(p,q,rng) for p,q in zip(json.loads(a)["panels"],survey["cohorts"],strict=True)]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify",action="store_true")
    verify=ap.parse_args().verify
    raw=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if verify:
        assert raw==OUT.read_text()
        print("Verified route controls, joined tag and recoil, and the loop, energy and Gibbs banks.")
    else:
        OUT.write_text(raw)
