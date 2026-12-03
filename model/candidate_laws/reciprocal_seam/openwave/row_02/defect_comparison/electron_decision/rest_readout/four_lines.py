"""Blind mass-shell spectroscopy from four moving components of an unshaped native launch."""

import argparse
import json
import math
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_checkout, tile_bytes
import sys

import numpy as np
from scipy.linalg import expm
from mpmath import iv

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p/"Lean/Geometry").is_dir())
sys.path.insert(0,str(HERE.parents[1]/"two_speed_release"))
from two_station import read_geometry, SOURCE, PARTNER, N

MODES = (2,4,6,8)
TIMES = (0,1,8,64)
ISSUED = 2**22
ALPHA = 0.01/256
SEED = 202612024011


def analyzer(target, entrance):
    """Compile the terminal yes vector through adjacent port splitters and local phases."""
    path = (entrance + np.arange(N)) % N
    weights = abs(target[path])
    rotations = []
    for i in range(N-1):
        remaining = np.linalg.norm(weights[i:])
        if remaining < 1e-14:
            break
        rotations.append((path[i],path[i+1], weights[i]/remaining,
                          np.linalg.norm(weights[i+1:])/remaining))
    def terminal(ket):
        vector = ket*np.exp(-1j*np.angle(target))
        for a,b,c,s in reversed(rotations):
            vector[a],vector[b] = c*vector[a]+s*vector[b], -s*vector[a]+c*vector[b]
        return vector[entrance]
    np.testing.assert_allclose([terminal(v) for v in np.eye(N)],target.conj(),atol=2e-13)
    return terminal


def signed_bank(rng, issued, admission, plus, minus):
    assert min(plus,minus) >= -2e-13 and 0 < plus+minus <= 1+2e-13
    plus,minus = max(0,plus),max(0,minus)
    incoming = int(rng.binomial(issued,admission))
    accepted = int(rng.binomial(incoming,min(1,plus+minus)))
    bright = int(rng.binomial(accepted,plus/(plus+minus)))
    value = 2*bright/accepted-1
    radius = math.sqrt(2*math.log(2/ALPHA)/accepted)
    return {"issued":issued,"birth_pass":incoming,"detector_pass":accepted,"plus":bright,
            "signed_reading":value,"radius":radius}


def pointer_phase(banks):
    x,y = (b["signed_reading"] for b in banks)
    radius = math.hypot(*(b["radius"] for b in banks))
    length = math.hypot(x,y)
    assert radius < length
    return math.atan2(y,x), math.asin(radius/length)


def acquire(case,launch,admission,h,fourier,shift,rng):
    read_at = 11
    frames = {t:expm(-1j*t*h)@launch for t in TIMES}
    ref = fourier[:,MODES[0]]
    poles, phase_labels = {}, {}
    # Translation is the cyclic permutation compiled from adjacent whole-stock
    # swaps. This register reads guide momentum modulo one reciprocal period.
    for j in MODES:
        mode = fourier[:,j]
        mode_reader = analyzer(mode,read_at)
        weight = abs(mode_reader(frames[1]))**2
        shift_phase = np.vdot(mode,shift@mode)
        books = [signed_bank(rng,ISSUED,admission,weight*(1+u)/2,weight*(1-u)/2)
                 for u in (shift_phase.real,shift_phase.imag)]
        angle,radius = pointer_phase(books)
        nearest = round(angle*N/(2*np.pi))
        assert nearest == j and abs(angle-2*np.pi*j/N)+radius < np.pi/N
        phase_labels[j] = {"terminal_axes":books,"angle":angle,"phase_radius":radius,"signed_mode":nearest}

    for j in MODES[1:]:
        mode = fourier[:,j]
        pair = [[analyzer((ref+sign*axis*mode)/np.sqrt(2),read_at) for sign in (1,-1)]
                for axis in (1,1j)]
        phase0 = error0 = None
        initial_window = [-2.5,2.5]  # independently declared free bandwidth, also covers the reference's measured gaps
        window = initial_window
        observations = []
        for t,state in frames.items():
            books = [signed_bank(rng,ISSUED,admission,abs(plus(state))**2,abs(minus(state))**2)
                     for plus,minus in pair]
            angle,radius = pointer_phase(books)
            observations.append({"exposure":t,"quadratures":books})
            if t == 0:
                phase0, error0 = angle, radius
                continue
            deltaphi = phase0-angle
            allowance = error0+radius
            turns = range(math.ceil((t*window[0]-deltaphi-allowance)/(2*np.pi)),
                          math.floor((t*window[1]-deltaphi+allowance)/(2*np.pi))+1)
            assert len(turns) == 1, (case,j,t,window,list(turns))
            center = (deltaphi+2*np.pi*turns[0])/t
            window = [max(window[0],center-allowance/t),min(window[1],center+allowance/t)]
            assert window[0] <= window[1]
        poles[j] = {"gap":center,"interval":window,"arrivals":observations}
    return {"translation":phase_labels,"lines":poles}


def interval(bounds):
    return iv.mpf(bounds)


def bounds(x):
    return [float(x.a),float(x.b)]


def invert(readings):
    """Estimate the missing absolute energy, speed scale and rest energy from differences."""
    lines = readings["lines"]
    n0,n1,n2,n3 = [readings["translation"][j]["signed_mode"] for j in MODES]
    q1,q2,q3 = (n*n-n0*n0 for n in (n1,n2,n3))
    def fit(first,second):
        e = (q1*second**2-q2*first**2)/(2*(q2*first-q1*second))
        scale = (2*e*first+first**2)/q1
        return e,scale
    a,b = (lines[j] for j in (n1,n2))
    e,scale = fit(a["gap"],b["gap"])
    rest = math.sqrt(e*e-scale*n0*n0)
    ee,ss = fit(interval(a["interval"]),interval(b["interval"]))
    rest_bounds = bounds(iv.sqrt(ee**2-ss*n0**2))
    # Rationalized prediction avoids subtracting two nearly equal interval-valued terms.
    # scale and e are correlated. Eliminate scale using the first fit line,
    # then bound the monotone prediction in e and first; q3/q1 > 1.
    # sqrt(e²+u(2 e f+f²))-e increases in both e and f for u>1.
    u = q3/q1
    def prediction(z,f):
        return u*(2*z*f+f*f)/(math.sqrt(z*z+u*(2*z*f+f*f))+z)
    assert float(ee.a)>0 and float(ss.a)>0 and u>1
    predicted_bounds = [prediction(float(ee.a),a["interval"][0]),
                        prediction(float(ee.b),a["interval"][1])]
    measured = lines[n3]["interval"]
    return {"inferred_rest_units_before_holdout":rest,
            "rest_simultaneous_99":rest_bounds,"fourth_gap_prediction":prediction(e,a["gap"]),
            "fourth_gap_prediction_99":predicted_bounds,"fourth_gap_reading":lines[n3]["gap"],
            "fourth_gap_reading_99":measured,"fourth_consistent":
                max(predicted_bounds[0],measured[0]) <= min(predicted_bounds[1],measured[1])}


def run():
    collider = archive_checkout()
    route = read_geometry(collider)
    geometry = json.loads(tile_bytes())
    case = next(x for x in geometry["cases"] if x["id"]==route["fixture"])
    stations = [cell["offset"] for cell in case["cells"]]
    contacts = {frozenset(((owner,a),(owner,b))) for owner in stations for a,b in geometry["internal"]}
    contacts.update(frozenset(((stations[i],a),(stations[j],b))) for i,a,j,b in case["gateways"])
    sites = [(s["station"],s["port"]) for s in route["sites"]]
    assert all(frozenset((s,sites[(i+1)%N])) in contacts for i,s in enumerate(sites))
    shift = np.eye(N)
    for i in range(N-1):
        shift[[i,i+1]] = shift[[i+1,i]]
    assert np.array_equal(shift,np.roll(np.eye(N),-1,axis=0))
    h = np.eye(N)-(shift+shift.T)/2
    index = np.arange(N)
    fourier = np.exp(2j*np.pi*np.outer(index,index)/N)/np.sqrt(N)
    source = np.eye(N)[SOURCE]
    singlet = (source-np.eye(N)[PARTNER])/np.sqrt(2)
    mass_control = 1.7
    c_control = 1.25
    # Arbitrary common energy zero. Neither calibration parameter nor this
    # offset enters the inverse. Use the same terminal detectors in the control.
    k = np.fft.fftfreq(N)*2*np.pi
    ctrl = (fourier*(np.sqrt(mass_control**2+c_control**2*k*k)+0.417))@fourier.conj().T
    rng = np.random.default_rng(SEED)
    results = {}
    for label,state,p,gen in (("partner_upper_original_lower",source,0.5,h),
                              ("untreated_forming_pair",singlet,1,h),
                              ("relativistic_reference",source,0.5,ctrl)):
        observed = acquire(label,state,p,gen,fourier,shift,rng)
        fitted = invert(observed)
        assert fitted["fourth_consistent"] == (label == "relativistic_reference"), (label,fitted)
        if label == "relativistic_reference":
            assert fitted["rest_simultaneous_99"][0] <= mass_control <= fitted["rest_simultaneous_99"][1]
        results[label] = {"records":observed,"blind_inversion":fitted}
    return {"fixture":4293383343,"sources":[route["sites"][i] for i in (SOURCE,PARTNER)],
            "terminal_receiver":route["sites"][11],"seed":SEED,"ring_ports":N,"mode_indices":list(MODES),
            "units":"radians per homogeneous exchange exposure; momentum from measured guide translation character",
            "coverage":"At least 99% jointly by Hoeffding and union bound on all conditional signed bins.",
            "reference_rest_energy_revealed_after_fit":mass_control,"arms":results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    path = HERE/"four-lines.json"
    receipt = json.dumps(run(),indent=2)+"\n"
    if args.write:
        path.write_text(receipt)
    else:
        assert path.read_text()==receipt
    print("Verified blind four-line mass inversion on two original launches and the independent reference.")
