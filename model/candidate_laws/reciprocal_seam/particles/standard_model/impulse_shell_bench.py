"""Try an independent actuator recoil and a held-out observer energy shell."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import atan2, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtr, ndtri
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from .matched_tag_observables import OUT as PRIOR, operator, phase_energy
from .released_pair_echo import BASE, SURVEY, load_geometry


OUT = Path(__file__).with_name("impulse-shell-bench.json")
N = 1 << 30
PHASE_N = 1 << 22
TAU = tuple(2.**j for j in range(-4,14))
EPSILON = sqrt(log(2*65536/.01)/(2*N))
PHASE_ERROR = np.arcsin(sqrt(2)*sqrt(2*log(2*65536/.01)/PHASE_N))
REQUESTS = (0,2,4,1,3,5,6,-4)
TRAIN = (2,4)


def shell_bounds(values, fn):
    out=[fn(*x) for x in product(*values)]
    return [float(min(out)),float(max(out))]


def interval(x):
    return [x[0],x[-1]]


def sq(a):
    low=0. if a[0]<=0<=a[-1] else min(a[0]**2,a[-1]**2)
    return [float(low),float(max(a[0]**2,a[-1]**2))]


def overlap(a,b):
    return bool(max(a[0],b[0])<=min(a[-1],b[-1]))


def meter_calibration(rng):
    # A separate supplied free pointer H=P^2/(2M), read through the sign of
    # its drifted position. Gaussian quadrature at fixed time is exact.
    mass,t,width=3.,1.,.8
    gamma=t/(mass*sqrt(width**2+(t/(2*width*mass))**2))

    def raw(j):
        bright=int(rng.binomial(N,ndtr(gamma*j)))
        q=bright/N
        assert EPSILON<q<1-EPSILON
        z=[float(ndtri(x)) for x in (q-EPSILON,q,q+EPSILON)]
        return bright,z

    a,b=raw(-1.),raw(1.)
    z0=[(a[1][0]+b[1][0])/2,(a[1][1]+b[1][1])/2,(a[1][2]+b[1][2])/2]
    scale=[(b[1][0]-a[1][2])/2,(b[1][1]-a[1][1])/2,(b[1][2]-a[1][0])/2]
    assert scale[0]>0

    def read(k):
        bright,z=raw(k)
        lo,hi=shell_bounds([interval(z),interval(z0),interval(scale)],lambda x,o,m:(x-o)/m)
        j=(z[1]-z0[1])/scale[1]
        assert lo<=k<=hi
        return {"right_of_zero_counts":bright,"impulse_interval_on_reference":[lo,j,hi]}

    controls=[{"standard_integrated_force":k,**read(k)} for k in (0.,-.5,.5,-1.8,1.8,-2.4,2.4)]
    return read,{"reference_mass_drift_time_initial_width":[mass,t,width],
                 "opposed_integrated_force_calibration_counts":[a[0],b[0]],
                 "calibrated_gaussian_link_offset":z0,"calibrated_gaussian_link_slope":scale,
                 "held_reference_checks":controls}


def read_line(energy,rng):
    """Independent relative-to-idle phase at dyadic exposure checkpoints."""
    assert TAU[0]*abs(energy)+PHASE_ERROR<pi
    previous=0.
    counts=[]
    for t in TAU:
        z=np.exp(1j*t*energy)
        xy=rng.binomial(PHASE_N,(1+np.array([z.real,z.imag]))/2)
        principal=atan2(2*xy[1]/PHASE_N-1,2*xy[0]/PHASE_N-1)
        turn=round((t*previous-principal)/(2*pi))
        previous=(principal+2*pi*turn)/t
        counts.append(xy.tolist())
    radius=PHASE_ERROR/TAU[-1]
    assert abs(previous-energy)<=radius
    return {"XY_bright_counts":counts,"phase_energy_interval":[previous-radius,previous,previous+radius]}


def infer(rows):
    def fit(r):
        return sq(r["target_energy_above_same_colour_reference"]),sq(r["impulse_meter"]["impulse_interval_on_reference"])
    first,second=(fit(rows[k]) for k in TRAIN)
    e0,p0=first
    e1,p1=second
    assert p1[0]>p0[1] and e1[0]>e0[1]
    # Enclose E² = G² + c²p² solutions without opening zero or held rows.
    speed=shell_bounds([e0,e1,p0,p1],lambda a,b,x,y:(b-a)/(y-x))
    g2=shell_bounds([e0,e1,p0,p1],lambda a,b,x,y:a-x*(b-a)/(y-x))
    assert g2[0]>0
    scores=[]
    for j,r in rows.items():
        if j in TRAIN:
            continue
        measurement=r["target_energy_above_same_colour_reference"]
        p2=sq(r["impulse_meter"]["impulse_interval_on_reference"])
        bound=shell_bounds([g2,speed,p2],lambda g,s,p:sqrt(g+s*p))
        scores.append({"setting":j,"predicted_energy":bound,"measured_energy":measurement,
                       "intervals_overlap":overlap(bound,measurement)})
    # Also anchor the fit directly to the recorded zero-impulse energy.
    g=sq(rows[0]["target_energy_above_same_colour_reference"])
    speed0=shell_bounds([e0,g,p0],lambda a,b,x:(a-b)/x)
    held_zero_anchor=[]
    for j,r in rows.items():
        if j in (0,TRAIN[0]):
            continue
        pred=shell_bounds([g,speed0,sq(r["impulse_meter"]["impulse_interval_on_reference"])],
                          lambda a,c,p:sqrt(a+c*p))
        held_zero_anchor.append({"setting":j,"predicted_energy":pred,
                                 "measured_energy":r["target_energy_above_same_colour_reference"],
                                 "intervals_overlap":overlap(pred,r["target_energy_above_same_colour_reference"])})
    return {"positive_squared_speed_range":speed,"rest_energy_range_without_zero_setting":[sqrt(g) for g in g2],
            "purely_held_settings":scores,"direct_zero_anchor_and_first_impulse":held_zero_anchor}


def phase_diff(signal,reference):
    a,b=(x["phase_energy_interval"] for x in (signal,reference))
    return [a[0]-b[2],a[1]-b[1],a[2]-b[0]]


def sharp_modes(routes,rng,read_impulse):
    n=len(routes)
    links=[(j,(j+1)%n) for j in range(n)]
    h,_=operator([(j,) for j in range(n)],links)
    X=np.arange(n)
    base=np.ones(n)/sqrt(n)
    bank=np.exp(-2j*pi*X[:,None]*X/n)/sqrt(n)
    # Separate readout actuator. Each booked compensation is tried on a
    # fresh copy, followed by the same zero-mode projector. No knowledge of
    # the launch dial is used to select the successful compensation.
    candidate_stops=range(1-n//2,n//2+1)
    erase=np.exp(2j*pi*np.asarray(list(candidate_stops))[:,None]*X/n)/sqrt(n)
    rows,ctrl={},{}
    for j in REQUESTS:
        k=2*pi*j/n
        # A supplied translation kick exp(i k(X-Y)) pushes the reference
        # coordinate backward. Only the reference's detector count is used
        # in fitting p². The drive setting supplies a label, not the input p.
        incident=read_impulse(-k)
        psi=np.exp(1j*k*X)*base
        e=np.vdot(psi,h@psi).real
        assert np.linalg.norm(h@psi-e*psi)<1e-11
        assert abs(e-(17-np.cos(k)))<1e-11
        evolved=expm_multiply(-9j*csr_matrix(h),psi)
        p=abs(bank@evolved)**2
        mode=rng.multinomial(PHASE_N,p/p.sum())
        assert mode[j%n]==PHASE_N
        stop=rng.binomial(PHASE_N,np.minimum(abs(erase@evolved)**2,1))
        successful=np.flatnonzero(stop==PHASE_N)
        assert len(successful)==1 and sum(stop)==PHASE_N
        observed_setting=candidate_stops[int(successful[0])]
        impulse=read_impulse(-2*pi*observed_setting/n)
        p_in=interval(incident["impulse_interval_on_reference"])
        p_out=interval(impulse["impulse_interval_on_reference"])
        assert overlap(p_out,[-p_in[1],-p_in[0]])
        # The separately prepared colour comparison is held on its
        # isolated aperture in both arms. It exchanges no energy here.
        colour=read_line(0.,rng)
        detector=read_line(e,rng)
        rows[j]={"target_selector_counts":mode.tolist(),
                 "terminal_zero_mode_counts_each_compensation":stop.tolist(),
                 "zero_mode_selected_compensation_setting":observed_setting,
                 "separate_launch_impulse_meter":incident,"impulse_meter":impulse,
                 "active_energy_detector":detector,"colour_only_energy_detector":colour,
                 "target_energy_above_same_colour_reference":phase_diff(detector,colour)}
        # A supplied relativistic dispersion is only a sensitivity control.
        comparison=read_line(sqrt(16**2+16*k*k),rng)
        colour_cal=read_line(0.,rng)
        ctrl[j]={"active_energy_detector":comparison,"colour_only_energy_detector":colour_cal,
                 "target_energy_above_same_colour_reference":phase_diff(comparison,colour_cal),
                 "impulse_meter":read_impulse(k)}
    sample,positive=infer(rows),infer(ctrl)
    assert overlap(positive["rest_energy_range_without_zero_setting"],[16.,16.])
    assert overlap(positive["positive_squared_speed_range"],[16.,16.])
    assert all(r["intervals_overlap"] for r in positive["purely_held_settings"])
    assert all(r["intervals_overlap"] for r in positive["direct_zero_anchor_and_first_impulse"])
    assert any(not r["intervals_overlap"] for r in sample["purely_held_settings"])
    return {"stop_compensation_menu":list(candidate_stops),"terminal_exposure_before_stop":9,
            "single_mobile_weak_tag":rows,"held_shell_tests":sample,
            "supplied_relativistic_calibration_readings":ctrl,"relativistic_control_held_tests":positive}


def same_packets(archive,survey,prior,rng,read_impulse):
    n,route,stub,edges,_=load_geometry(archive,survey)
    src=prior["source_and_receiver_ports"][0]
    colour_centre=prior["reference_initial_port"]
    dw=prior["clock_exposure"]
    cut=tuple(prior["removed_route_seam_in_redirected_control"])
    records=[]
    def bump(centre,k):
        dx=(np.arange(n)-centre+n//2)%n-n//2
        u=np.where(abs(dx)<=1,np.exp(-dx**2/2 + 1j*k*dx),0.)
        return np.r_[u/np.linalg.norm(u),0.]
    space=[(a,b) for a in range(n+1) for b in range(n+1) if a!=b]
    a,b=np.asarray(space).T
    colour=bump(colour_centre,0.)
    selector=np.exp(-2j*pi*np.arange(n)[:,None]*np.arange(n)/n)/sqrt(n)
    for name,allowed in (("side_parked",edges[:-1]),("side_open",edges),("detour",[e for e in edges if e!=cut])):
        H,_=operator(space,allowed)
        Hr,_=operator([(a,) for a in range(n+1)],allowed)
        c,W=eigh(Hr); colour_ref=phase_energy(c,abs(W.T@colour)**2,rng)
        e,V=eigh(H)
        run=[]
        for j in (0,2,6,-4):
            k=2*pi*j/n
            initial=bump(src,k)[a]*colour[b]
            w=V.T@initial; propagated=V@(np.exp(-1j*dw*e)*w)
            if j in (0,6):
                np.testing.assert_allclose(propagated,expm_multiply(-1j*dw*csr_matrix(H),initial),atol=2e-10)
            weights=abs(V.T@propagated)**2
            np.testing.assert_allclose(weights,abs(w)**2,atol=2e-11)
            energy=phase_energy(e,weights,rng)
            phase_a=energy["energy_interval_against_idle"]
            phase_b=colour_ref["energy_interval_against_idle"]
            pos=np.bincount(a,weights=abs(propagated)**2,minlength=n+1)
            counts=rng.multinomial(PHASE_N,pos/pos.sum())
            grid=np.zeros((n+1,n+1),complex);grid[a,b]=propagated
            h=np.r_[(abs(selector@grid[:n,:])**2).sum(axis=1),pos[-1]]
            np.testing.assert_allclose(h.sum(),1,atol=1e-10)
            run.append({"setting":j,"impulse_meter":read_impulse(-k),"unfiltered_energy_meter":energy,
                        "tag_excess_energy_against_same_colour_only":
                            [phase_a[0]-phase_b[2],phase_a[1]-phase_b[1],phase_a[2]-phase_b[0]],
                        "terminal_tag_port_counts_including_stub":counts.tolist(),
                        "separate_terminal_tag_mode_counts_including_stub":
                            rng.multinomial(PHASE_N,h/h.sum()).tolist()})
        records.append({"menu":name,"colour_only_energy_meter":colour_ref,"packet_readings":run})
    return records


def run():
    data=[p.read_bytes() for p in (BASE,SURVEY,PRIOR)]
    raw,survey,prior=map(json.loads,data)
    assert survey["collision_input_sha256"]==sha256(data[0]).hexdigest()
    assert prior["geometry_and_calibration_sha256"]==[sha256(p).hexdigest() for p in data[:2]]
    rng=np.random.default_rng(202612031811)
    read,cal=meter_calibration(rng)
    out=[]
    for p,q,r in zip(raw["panels"],survey["cohorts"],prior["panels"],strict=True):
        ports=r["native_cycle_ports"]
        out.append({"birth":p["birth"],"guide_ports":len(ports),
                    "sharp_tag_on_closed_guide_with_parked_colour":sharp_modes(ports,rng,read),
                    "same_colliding_packet_and_reference_as_prior_energy_comparison":same_packets(p,q,r,rng,read)})
    training=out[0]["sharp_tag_on_closed_guide_with_parked_colour"]
    held=out[1]["sharp_tag_on_closed_guide_with_parked_colour"]
    a18_to_a30={}
    for label,model_key,records_key in (
        ("tag","held_shell_tests","single_mobile_weak_tag"),
        ("control","relativistic_control_held_tests","supplied_relativistic_calibration_readings"),
    ):
        params=training[model_key]
        g2=sq(params["rest_energy_range_without_zero_setting"])
        velo=params["positive_squared_speed_range"]
        a18_to_a30[label]=[]
        for setting,row in held[records_key].items():
            p=sq(row["impulse_meter"]["impulse_interval_on_reference"])
            pred=shell_bounds([g2,velo,p],lambda a,c,q:sqrt(a+c*q))
            obs=row["target_energy_above_same_colour_reference"]
            a18_to_a30[label].append({"30_port_setting":setting,"prediction_from_18_port_fit":pred,
                                      "observation":obs,"intervals_overlap":overlap(pred,obs)})
    assert all(row["intervals_overlap"] for row in a18_to_a30["control"])
    return {"scope":"Fresh simulation on registered Level 13 rings. A commissioned ballistic pointer measures recoil of a supplied kick actuator. Mapping its impulse to effective-bulk particle momentum is not established.",
            "fixtures_sha256":[sha256(p).hexdigest() for p in data],"recoil_shots_per_bank":N,
            "phase_shots_per_sharp_line_quadrature":PHASE_N,"sharp_line_clock_exposures":TAU,
            "calibration":cal,"training_nonzero_settings":TRAIN,"panels":out,"transfer_18_fit_to_30":a18_to_a30}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    check=parser.parse_args().verify
    doc=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if check:
        assert doc==OUT.read_text()
        print("Verified independent actuator recoil, energy comparisons and withheld shell tests.")
    else:
        OUT.write_text(doc)
