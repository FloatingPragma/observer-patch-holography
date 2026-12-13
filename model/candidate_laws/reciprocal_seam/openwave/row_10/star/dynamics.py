"""Resolve beat frequencies and mixing weights from survival records, then predict appearance."""

import argparse
from fractions import Fraction as F
from itertools import permutations, product
import json
from math import acos, asin, comb, cos, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import eigh, expm

from ..charged_tags.columns import digest, require
from ..charged_tags.measure import check_equal, compare_angles, coordinates, encode, rounded
from .native import HERE, lock

EPS = 1e-9
IDS = range(3)
I = np.eye(3)
# A positive turn advances position j to j+1. Columns of F label its three eigenvalues.
OMEGA = np.exp(2j*pi/3)
CYCLIC = (OMEGA**(-np.outer(np.arange(3),np.arange(3))))/sqrt(3)
TRAIN = tuple(range(0,37,6))
HELD = (1,2,3,4,5,8,9,13,17,25,41,64,97,128,181,256,283,384,512,577,768,1024)
KAPPA, H = 18, F(1,3)


def check(x, y, why, tol=EPS):
    require(np.max(abs(np.asarray(x)-np.asarray(y))) < tol, why)


def columns():
    lock()
    require(digest(HERE/"columns.json")=="97ad07baeec629a507fc39f02d1ab43ef048556d95718292d7723113a90ec381",
            "Unrecognized native inputs")
    return json.loads((HERE/"columns.json").read_text())


def head(c):
    """Accept a changed occupied probe and a common return arm at both vertices."""
    eff = []
    for block in [c["vertex"][:3],c["vertex"][3:]]:
        arms = np.zeros((3,3,3))
        for j,row in enumerate(block):
            for a,r in enumerate(row):
                if r["post"][0]==1 and r["post"][1]!=r["prior"][1]:
                    require(r["target"] in IDS,"unresolved address")
                    arms[a,r["target"],j]+=1
        op = arms.sum(axis=0)/3
        check(op,I/3,"signed return")
        eff.append(op)
    swaps = [I[:,indices] for indices in np.array(c["permutations"][:3]).T]
    check(c["permutations"][:3],c["permutations"][3:],"intertwining")
    turn = swaps[0]@swaps[1]
    check(turn@CYCLIC,CYCLIC@np.diag(OMEGA**np.arange(3)),"charged cycle")
    odd = [(I-s)/2 for s in swaps]
    check(CYCLIC.conj().T@sum(odd)@CYCLIC,np.diag([0,1.5,1.5]),"odd invariant")
    for k in IDS:
        port = (I+OMEGA**(-k)*turn+OMEGA**(-2*k)*turn@turn)/3
        check(port,np.outer(CYCLIC[:,k],CYCLIC[:,k].conj()),"three projectors")
    check(abs(CYCLIC[0])**2,I.sum(axis=0)/3,"all three launch tags")
    return eff,odd


def readings(c,face=1,kick=1,sign=1):
    q, = [p for p in c["probes"] if (p["face"],p["kick"],p["sign"])==(face,kick,sign)]
    shifts = [F(v) for v in q["shifts"]]
    w = [c["vertex"][j][j]["write"] for j in IDS]
    require(w == [-c["vertex"][3+j][j]["write"] for j in IDS],"return current")
    gram = c["gram"]
    whole = 3*gram[face][face]
    half = -9*gram[face][(face+1)%3]
    require(2*half == whole,"clock phase")
    theta = H*whole/KAPPA
    z = [H*v*write/KAPPA for v,write in zip(shifts,w,strict=True)]
    return theta,z


def exposure(odd,period,z,order="centred"):
    """A finite pulse. Only the continuous control exponentiates the sum."""
    a = float(period)*odd
    d = np.diag([float(v) for v in z])
    part = expm(-0.5j*a)
    field = expm(-1j*d)
    if order=="centred":
        turn = part@field@part
    elif order=="odd-first":
        turn = field@part@part
    elif order=="field-first":
        turn = part@part@field
    elif order=="simultaneous":
        turn = expm(-1j*(a+d))
    else:
        raise ValueError(order)
    check(turn@turn.conj().T,I,"unitary passage")
    return turn


def clocks(theta, n):
    """An auxiliary dimer. Two readouts resolve the sense. One sees cos nθ, one sin nθ."""
    a = np.array([[1,-1],[-1,1]])/2
    v = expm(-1j*n*float(theta)*a)[:,0]
    p = abs(v[0])**2
    plus = abs(np.array([1,-1j])@v)**2/2
    check([2*p-1,2*plus-1],[cos(n*float(theta)),sin(n*float(theta))],"clock signs")
    return [float(p),float(plus)]


def observation(op,n,source=CYCLIC,receiver=CYCLIC,copy=False):
    passage = np.linalg.matrix_power(op,n)
    if copy:
        p = (abs(receiver)**2).T@abs(passage)**2@abs(source)**2
    else:
        p = abs(receiver.conj().T@passage@source)**2
    check(p.sum(axis=1),np.ones(3),"sums over starts")
    check(p.sum(axis=0),np.ones(3),"sums over finishes")
    return p.T


def raw_joint(eff,op,n):
    launch = abs(CYCLIC[0,:])**2
    addr = CYCLIC@np.diag(CYCLIC[0,:].conj())
    departure = eff[0]@addr
    transferred = np.linalg.matrix_power(op,n)@departure
    detected = eff[1]@transferred
    joint = abs(CYCLIC.conj().T@detected)**2
    dep = (abs(departure)**2).sum(axis=0)
    leave = launch-dep
    miss = dep-joint.sum(axis=0)
    check(leave+miss+joint.sum(axis=0),launch,"every launched copy accounted")
    check(joint.T*243,observation(op,n),"all joint yields")
    return dict(joint=joint.T,launch_rejected=leave,receiver_rejected=miss)


def inverse(survival, stride=6):
    """Even autocorrelation -> three cosine nodes by a Hankel pencil.

    No generator, cyclic tags, field, angles or phase inputs. The increasing gap convention
    orders the small pair below the distant line. Global frequency reflection remains.
    """
    values = np.asarray(survival)
    require(values.shape==(7,3) and np.all(values>=-EPS) and np.all(values<=1+EPS),"response range")
    check(values[0],np.ones(3),"zero-delay calibration")
    record = values[:,0]
    g = [record[k]-(record[abs(k-1)]+record[k+1])/2 for k in range(6)]
    moment = np.array([sum(comb(k,j)*g[abs(k-2*j)] for j in range(k+1))/2**k for k in range(6)])
    index = np.add.outer(np.arange(3),np.arange(3))
    gram = moment[index]
    require(np.linalg.eigvalsh(gram)[0]>1e-11,"unresolved third frequency")
    nodes = eigh(moment[index+1],gram,eigvals_only=True)[::-1]
    require(np.max(abs(nodes))<1,"frequency outside pass band")
    gaps = np.arccos(nodes)/stride
    check(gaps[2],gaps[0]+gaps[1],"gap addition")
    require(gaps[0]<gaps[1] and gaps[-1]<pi/stride,"alias or repeated gap")
    matrix = 2*(1-np.cos(np.outer(stride*np.arange(7),gaps)))
    products = np.linalg.lstsq(matrix,1-values,rcond=None)[0].T
    require(np.min(products)>EPS,"zero product")
    check(matrix@products.T,1-values,"recovered survival")
    a,b,c = products.T
    weights = np.array([np.sqrt(a*c/b),np.sqrt(a*b/c),np.sqrt(b*c/a)]).T
    check(weights.sum(axis=0),np.ones(3),"mode normalization")
    check(weights.sum(axis=1),np.ones(3),"tag normalization")
    return dict(gaps=gaps,weights=weights,products=products,gram_minimum=float(np.linalg.eigvalsh(gram)[0]),
                condition=float(np.linalg.cond(matrix)))


def orientation(w):
    """Magnitude of the imaginary quartet from the triangle of any two different rows."""
    size = []
    for a,b in [(0,1),(1,2),(2,0)]:
        x,y,z = w[a]*w[b]
        size.append(sqrt(max(0,x*y-((z-x-y)/2)**2)))
    check(size,np.full(3,size[0]),"area closure")
    return size[0]


def forecast(fit,sign,n):
    """Forward law from the nine positive weights and the separately measured orientation."""
    w = fit["weights"]
    small,large,span = fit["gaps"]
    phase = [0,small,span]
    j = orientation(w)*sign
    p = np.zeros((3,3))
    for a,b in product(IDS,repeat=2):
        v = w[a]*w[b]
        p[a,b] = v.sum()
        for i,k,l in [(0,1,2),(1,2,0),(2,0,1)]:
            re = (v[l]-v[i]-v[k])/2 if a!=b else w[a,i]*w[a,k]
            im = j*([0,1,-1][(b-a)%3])
            angle = n*(phase[i]-phase[k])
            p[a,b] += 2*(re*cos(angle)+im*sin(angle))
    return p


def analytic(theta,z):
    """Independent symmetric-pulse solution on reserved gateway zero."""
    h = float(theta)/2
    eta = float(z[1])
    check([float(z[0]),float(z[2])],[0,-eta],"midpoint")
    chi = acos(cos(h)*cos(eta))
    x = tan(h)/tan(chi)
    weights = [(1+x)/3,1/3,(1-x)/3]
    return np.array([chi-h,chi+h,2*chi]),np.array(weights),-sqrt(3)*sin(eta)/sin(chi)/18


def spectral(op):
    eig, vec = np.linalg.eig(op)
    idx = np.argsort(-np.angle(eig))
    angles = -np.angle(eig[idx])
    check(vec.conj().T@vec,I,"orthogonality")
    w = abs(CYCLIC.conj().T@vec[:,idx])**2
    return np.array([angles[1]-angles[0],angles[2]-angles[1],angles[2]-angles[0]]),w


def check_reference(w):
    # Retain the older fixed envelopes and show the later solar constraint separately.
    prev = compare_angles(w)
    passed = []
    for t in prev["relabellings"]:
        row = w[t["tags"][0],list(t["modes"])]
        s12 = row[1]/(1-row[2])
        if not t["outside"] and abs(s12-0.3036)<=3*0.0064:
            passed.append([t["tags"],t["modes"]])
    return dict(pdg_envelope=prev["compatible"],also_juno_solar=len(passed),
                pdg_assignments=[[t["tags"],t["modes"]] for t in prev["relabellings"] if not t["outside"]])


def case(c,odd,kick,sign,order,price=1):
    theta,z = readings(c,kick=kick,sign=sign)
    op = exposure(odd,theta*price,z,order)
    row = dict(kick=kick,circuit=sign,ordering=order,exchange=price)
    if all(v==0 for v in z):
        check(observation(op,27)[0],[1,0,0],"field blank")
        return dict(**row,resolution="repeated",electron_survival=1.)
    gaps,w = spectral(op)
    return dict(**row,gaps=gaps,ratio=float(gaps[0]/gaps[2]),weights=w,angles=coordinates(w),
                comparisons=check_reference(w))


def infer(op):
    survival = [np.diag(observation(op,n)) for n in TRAIN]
    # Keep everything past sixteen decimal places out of the inverse problem.
    logged = np.round(survival,16)
    return logged,inverse(logged)


def run():
    order = columns()
    c = order["columns"]
    eff,odd = head(c)
    theta,z = readings(c)
    op = exposure(odd[1],theta,z)
    logged,fit = infer(op)
    gaps,w = spectral(op)
    analytic_gaps,electron,signed_j = analytic(theta,z)
    check(fit["gaps"],gaps,"spectrum")
    check(fit["weights"],w,"inferred weights")
    check(w[1],w[2],"equal conjugate-tag returns")
    check(gaps,analytic_gaps,"signed echo formula")
    check(w[0],electron,"mixing from the gaps alone")
    check(orientation(fit["weights"]),abs(signed_j),"oriented area")
    signed = int(np.sign(signed_j))
    p,clock,disagreement = {},{},[]
    for n in TRAIN+HELD:
        direct = observation(op,n)
        p[n] = direct
        prediction = forecast(fit,signed,n)
        disagreement.append(float(np.max(abs(direct-prediction))))
        check(direct,prediction,"reserved channel")
        clock[n] = clocks(theta,n)
        check(direct,observation(op,n,CYCLIC.conj(),CYCLIC.conj()).T,"conjugate tags")
        check(observation(op,n,copy=True),np.ones((3,3))/3,"copied label")
    threshold = max(disagreement)
    controls = []
    for k,s in product([0,1],[-1,0,1]):
        for opening in ("centred","odd-first","field-first","simultaneous"):
            controls.append(case(c,odd[1],k,s,opening))
    controls.append(case(c,odd[1],1,1,"centred",0.5))
    alt = exposure(odd[1],0,z)
    alt_spectra,_ = spectral(alt)
    check(alt_spectra[0],alt_spectra[1],"no odd phase")
    alt_gauge = {}
    for k,a in enumerate(odd):
        phase,drive = readings(c,face=k)
        moved = exposure(a,phase,drive)
        check(observation(moved,17),p[17],"cyclic transport")
        alt_gauge[k] = observation(exposure(a,theta,z),17)
    n = 17
    error = max(abs(forecast(fit,-signed,n)-p[n]).flat)
    require(error>0.001,"untested orientation")
    try:
        infer(exposure(odd[1],theta,[0,0,0]))
    except ValueError as exc:
        require("unresolved" in str(exc),"wrong refusal")
    else:
        raise ValueError("A repeated spectrum was accepted")
    s12 = w[0,1]/(1-w[0,2])
    diag = dict(ordered=coordinates(w),sin2_12=float(s12),sin2_13=float(w[0,2]),sin2_23=float(w[1,2]/(1-w[0,2])),
                older_and_newer=check_reference(w),solar_residual_in_reported_errors=float((s12-.3036)/.0064),
                gap_ratio=float(gaps[0]/gaps[2]),juno_normal_central_ratio=7.388e-5/2.509e-3)
    check(p[0],I,"identity")
    require(max(abs(np.asarray(list(p.values()))-I).flat)>0.001,"no conversion")
    receive_only = observation(op,0,receiver=CYCLIC.conj())
    check(receive_only,I[[0,2,1]],"zero delay sense control")
    # These correlations travel through every transfer permutation, including all intervening stations.
    ranges = []
    for link in order["links"]["202"]:
        length = link["ping"][0]
        m = I[:,[row["target"] for row in link["accepted"]]]
        for interval in [1,2,3,8]:
            total = interval*length
            check(observation(m@op,total),forecast(fit,signed,total),"independent range")
            ranges.append(dict(ends=link["ends"],length=length,waits_per_pitch=interval,
                               waits=total,conditional=observation(op,total)))
    return dict(scope="Conditional three-gateway signal. Counts are computed Born probabilities.",
                tags="0,+,-. Matrices have source rows. Ratio is small gap over full span.",
                clock_phase=str(theta),phase_steps=list(map(str,z)),tagged_yield="1/81",unconditional_cell="P/243",
                train=list(TRAIN),train_survival_16_places=[[format(float(v),".16f") for v in row] for row in logged],
                fit=fit,signed_area=signed_j,angle_checks=diag,max_held_error=threshold,
                held=[dict(n=k,clock=clock[k],conditional=p[k]) for k in HELD],
                raw_at_17=raw_joint(eff,op,17),ranges=ranges,
                wrong_orientation_error_at_17=float(error),receiver_sense_only_at_zero=receive_only,
                label_copied=observation(op,17,copy=True),stationary_alternative=alt_gauge,
                no_exchange_at_17=observation(alt,17),controls=controls)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    result = rounded(run())
    if args.verify:
        check_equal(json.loads(encode(result)),json.loads((HERE/"readings.json").read_text()))
    else:
        print(encode(result),end="")
