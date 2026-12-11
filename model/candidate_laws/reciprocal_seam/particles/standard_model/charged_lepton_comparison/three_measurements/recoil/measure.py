"""Frequency herald, two-gateway impulse and independent signed position readout of one lower."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import eigh, expm
import sympy as sp

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ...face import MANIFEST
from ...material_return.experiment import operator


HERE = Path(__file__).resolve().parent
STUDY = HERE.parent.parent
BANDS = [5, sp.sqrt(5), -1, -sp.sqrt(5)]


def number(x):
    return round(float(x), 11)


def setup(fixture):
    record = json.loads((STUDY/"readings.json").read_bytes())["archive"]["marked_turn"]
    first = record["birth_edge"]
    rim = record["rim"][first:] + record["rim"][:first]
    assert [e["owners"][0] for e in rim] == fixture["rim"]
    assert fixture["manifest_sha256"] == MANIFEST
    assert [rim[0]["ports"],rim[1]["ports"]] == [[8,10],[3,0]]
    gates = [tuple(12*(i+j)+p for j,p in enumerate(edge["ports"])) for i,edge in enumerate(rim[:2])]
    local = [(12*k+a,12*k+b) for k in range(3) for a,b in CELL_SEAMS]
    H = sum(operator(36,a,b) for a,b in local+gates)
    # A common cell contrast of 40 and all common electric/spectator energy
    # cancel in every subsequent reading. The residual material matrix is H0.
    h = H-40*np.eye(36)
    x = np.repeat(np.arange(3),12)
    current = 1j*(h*x[None,:]-x[:,None]*h)
    return rim,gates,local,h,x,current


def exact_filters(gates):
    a = sp.zeros(12)
    for i,j in CELL_SEAMS:
        a[i,j]=a[j,i]=1
    powers = [a**j for j in range(4)]
    roots = sp.symbols("x")
    minimum = sp.Poly(sp.prod(roots-l for l in BANDS).expand(),roots)
    assert sum((v*a**j for j,v in enumerate(minimum.all_coeffs()[::-1])),sp.zeros(12)) == sp.zeros(12)
    inlet = [gates[0][0],gates[0][1]%12,gates[1][1]%12]
    middle_out = gates[1][0]%12
    for level in BANDS:
        others = [v for v in BANDS if v != level]
        polynomial = sp.Poly(sp.prod((roots-y)/(level-y) for y in others).expand(),roots)
        co = [sp.simplify(v) for v in polynomial.all_coeffs()[::-1]]
        def entry(i,j):
            return sp.simplify(sum(c*g[i,j] for c,g in zip(co,powers,strict=True)))
        p, t = entry(inlet[1],inlet[1]), entry(middle_out,inlet[1])
        assert all(entry(q,q)==p for q in inlet)
        P = sum(float(c)*np.asarray(g,dtype=float) for c,g in zip(co,powers,strict=True))
        assert np.allclose(P@P,P) and np.allclose(np.asarray(a,dtype=float)@P,float(level)*P)
        columns = np.concatenate([P[:,q]/np.sqrt(float(3*p)) for q in inlet])
        yield level,p,t,P,columns


def read_bonds(v,edges):
    odd = sum(abs(v[i]-v[j])**2/2 for i,j in edges)
    contrast = sum(abs(v[i])**2+abs(v[j])**2 for i,j in edges)
    return float(odd),float(contrast)


def owners(v):
    return np.sum(abs(v.reshape(3,12))**2,axis=1)


def band_panel(p,t,P,packet,gates,local,h,x,current):
    d = sp.simplify((p+t)/3)
    changed = sp.simplify((p-t)/3)
    energies,modes = eigh(h)
    def propagate(state,time):
        return modes@(np.exp(-1j*energies*time)*(modes.T@state))
    shutter = np.kron(np.eye(3),P)
    def expectation(v,op):
        return float(np.vdot(v,op@v).real)
    def bank(v):
        readings = [read_bonds(v,edges) for edges in [local,[gates[0]],[gates[1]]]]
        total = sum(odd+KAPPA*contrast for odd,contrast in readings)-40
        assert abs(total-expectation(v,h))<8e-13
        return readings,total
    _,base = bank(packet)
    assert np.isclose(expectation(packet,current),0)
    # Neutral dimer first passage probability sin(t/2)^2 calibrates this angle.
    dwell = np.pi/8
    def probability_record(v):
        released = propagate(v,dwell)
        return dict(owner=[number(z) for z in owners(released)],
                    same_local_band=number(expectation(released,shutter)),
                    overlap_with_launch=number(abs(np.vdot(v,released))**2))
    readings = []
    for label,q in [("0",0),("pi/6",np.pi/6),("pi/3",np.pi/3),("pi/2",np.pi/2),
                    ("3pi/4",3*np.pi/4),("-pi/2",-np.pi/2)]:
        v = packet*np.exp(1j*q*x)
        meters,E = bank(v)
        v0 = expectation(v,current)
        assert np.isclose(E-base,float(d)*(1-np.cos(q)))
        assert np.isclose(v0,float(d)*np.sin(q))
        # Read the central charge displacement from signed launches on fresh
        # copies. This uses three occupancy probabilities and no current meter.
        estimates = []
        for eps in [.002,.001]:
            delta = owners(propagate(v,eps))-owners(propagate(v.conjugate(),eps))
            estimates.append(float(np.dot(np.arange(3),delta)/(2*eps)))
        extrapolated = (4*estimates[1]-estimates[0])/3
        assert abs(extrapolated-v0)<3e-10
        readings.append(dict(gradient=label,work=number(E-base),signed_current=number(v0),
                             signed_position_slope=number(extrapolated),
                             odd_and_load_contrast=[[number(y) for y in pair] for pair in meters],
                             after_quarter_of_neutral_half_transfer=probability_record(v)))
    flipped = np.where(x==2,-1,1)*packet
    assert np.isclose(expectation(flipped*np.exp(1j*x*np.pi/2),current),float(changed))
    # Complete which-owner copying removes the effect of a later phase gradient.
    for site in range(3):
        projected = np.where(x==site,packet,0)
        assert np.isclose(expectation(projected,current),0)
        assert np.isclose(expectation(projected,h),expectation(projected*np.exp(1j*x),h))
    return dict(gateway_occupancy=sp.sstr(p),overlap_between_middle_ports=sp.sstr(t),
                curvature=sp.sstr(d),inverse_curvature=sp.sstr(sp.simplify(1/d)),
                inverse_curvature_numeric=number(1/d),opposite_terminal_phase_curvature=sp.sstr(changed),
                zero_gradient_energy_above_40=number(base),
                zero_gradient_energy_variance=number(expectation(packet,h@h)-base**2),
                duration=np.pi/8,neutral_dimer_transfer_probability=number(np.sin(dwell/2)**2),
                graduated_readings=readings)


def shell_test():
    # In units of the measured D, set k=K/D, r=R/D, and let u absorb
    # the independent but otherwise unrestricted momentum and speed units.
    k1 = 1-sp.sqrt(3)/2
    k2 = sp.Rational(1,2)
    rest = sp.simplify((4*k1**2-k2**2)/(2*(k2-4*k1)))
    unit = sp.simplify(k1**2+2*rest*k1)
    predicted = sp.simplify(sp.sqrt(rest**2+9*unit)-rest)
    residual = sp.simplify(9*unit-2*rest-1)
    assert residual == (sp.sqrt(3)-1)/4 and residual.is_positive
    return dict(fitted_at=["pi/6","pi/3"],rest_over_D=str(rest),
                squared_cp_at_pi_over_six_over_D_squared=str(unit),held_gradient="pi/2",
                predicted_work_over_D=number(predicted),observed_work_over_D=1,
                held_squared_shell_residual=sp.sstr(residual))


def calibrate():
    """Two coherent endpoint alternatives check the input plates on a fresh tagged dimer."""
    half = expm(-1j*np.pi*operator(2,0,1)/2)
    angles = []
    for q in (0,np.pi/6,np.pi/3,np.pi/2,3*np.pi/4,-np.pi/2):
        state = np.array([1,np.exp(1j*q)])/np.sqrt(2)
        odd,_ = read_bonds(state,[(0,1)])
        left_after_half = abs((half@state)[0])**2
        decoded = np.arctan2(1-2*left_after_half,1-2*odd)
        assert abs(q-decoded)<4e-15
        angles.append(dict(angle=number(q),odd=number(odd),left_after_half=number(left_after_half),
                           decoded=number(decoded)))
    clock = expm(-1j*np.pi*operator(2,0,1)/8)@np.array([1,0])
    assert np.isclose(abs(clock[1])**2,np.sin(np.pi/16)**2)
    return dict(charged_dimer_phase_plates=angles,neutral_clock_at_pi_over_eight=number(abs(clock[1])**2))


def signed_counts(v,gates,rng):
    """The disjoint portals admit one signed current read on each prepared copy."""
    plus = sum(abs(v[a]-1j*v[b])**2/2 for a,b in gates)
    minus = sum(abs(v[a]+1j*v[b])**2/2 for a,b in gates)
    n = 2**20
    left,miss,right = rng.multinomial(n,[minus,1-minus-plus,plus])
    mean = (right-left)/(2*n)
    # Four bands, two tails, trial scores in [-1/2,+1/2].
    half_width = np.sqrt(np.log(2*len(BANDS)/.01)/(2*n))
    return dict(minus=int(left),miss=int(miss),plus=int(right),mean=number(mean),
                simultaneous_99_interval=[number(mean-half_width),number(mean+half_width)])


def prepare_sharp_inlets(gates):
    # An isolated physical half exchange can split the charge into the third
    # owner. The middle cell temporarily carries it from port 10 via port 2
    # to port 3. Restore the middle address before the local frequency herald.
    first,second=gates
    state=np.eye(36,dtype=complex)[:,first[0]]
    t=2*np.arccos(1/np.sqrt(3))
    state=expm(-1j*t*operator(36,*first))@state
    inside=[(10,2),(2,3)]
    for i,j in inside:
        assert tuple(sorted((i,j))) in CELL_SEAMS
        state[[12+i,12+j]]=state[[12+j,12+i]]
    state=expm(-1j*np.pi/2*operator(36,*second))@state
    for i,j in reversed(inside):
        state[[12+i,12+j]]=state[[12+j,12+i]]
    occupied=[first[0],first[1],second[1]]
    assert np.array_equal(np.flatnonzero(abs(state)>1e-10),occupied)
    phases=np.angle(state[occupied])
    phase_aligned=state*np.repeat(np.exp(-1j*phases),12)
    assert np.allclose(phase_aligned[occupied],1/np.sqrt(3))
    return list(map(number,phases))


def measure(collider):
    fixture_file = STUDY/"material_return/fixture.json"
    fixture=json.loads(fixture_file.read_bytes())
    native=json.loads(subprocess.check_output(["node",str(HERE/"source.mjs"),str(fixture_file),str(collider)]))
    rim,gates,local,h,x,current=setup(fixture)
    bands={}
    rng = np.random.Generator(np.random.PCG64(fixture["face"]))
    for level,p,t,P,packet in exact_filters(gates):
        row=band_panel(p,t,P,packet,gates,local,h,x,current)
        row["rank"]=int(p*12)
        row["closed_local_excitation_energy"]=sp.sstr((5-sp.sympify(level))/2)
        row["signed_pi_over_two_draws"]=signed_counts(packet*np.exp(1j*np.pi*x/2),gates,rng)
        lo,hi=row["signed_pi_over_two_draws"]["simultaneous_99_interval"]
        assert lo < float((p+t)/3) < hi
        bands[str(level)]=row
    nonuniform = sorted(bands[str(l)]["signed_pi_over_two_draws"]["simultaneous_99_interval"] for l in BANDS[1:])
    assert all(b[0]>a[1] for a,b in zip(nonuniform,nonuniform[1:]))
    # The previous triangle modes share the same first-portal amplitude and
    # the second portal lies outside their middle-cell triangle.
    old=[]
    for k in range(3):
        v=np.zeros(36,complex)
        for i,triangle in enumerate([fixture["triangle_at_source"],fixture["triangle_at_receiver"],[0,1,5]]):
            v[np.array(triangle)+12*i]=np.exp(2j*np.pi*k*np.arange(3)/3)/3
        response=float(np.vdot(v*np.exp(1j*np.pi*x/2),current@(v*np.exp(1j*np.pi*x/2))).real)
        assert np.isclose(response,1/9)
        old.append(number(response))
    inertias=sorted(bands[str(l)]["inverse_curvature_numeric"] for l in BANDS[1:])
    return dict(manifest_sha256=fixture["manifest_sha256"],face=fixture["face"],
                stations=fixture["rim"][:3],ports=[r["ports"] for r in rim[:2]],native=native,
                calibration=calibrate(),current_sampler=dict(generator="PCG64",seed=fixture["face"],draws_per_band=2**20),
                inlets_alignment_phase_to_remove=prepare_sharp_inlets(gates),
                earlier_three_cyclic_modes_curvatures=old,band_records=bands,
                three_nonuniform_inertia_ratios=[number(m/inertias[0]) for m in inertias],
                positive_mass_shell=shell_test())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider",type=Path)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    out=json.dumps(measure(args.collider.resolve()),indent=2,allow_nan=False)+"\n"
    if args.verify:
        if (HERE/"readings.json").read_text()!=out:
            raise SystemExit("Recoil readings changed")
    else:
        print(out,end="")
