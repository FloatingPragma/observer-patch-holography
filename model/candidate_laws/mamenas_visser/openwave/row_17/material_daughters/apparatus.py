"""Native factor maps for the source, complete recorded signs and triplet shell clock."""
import hashlib
import itertools
import math

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as cat

I=np.eye(3)
SWAP=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
PLUS=(np.eye(9)+SWAP)/2
FOURIER=cat.AXES[1]
D=cat.determinant().reshape(3,3,3)
POST=2**44
CAL_SHOTS=2**21
SHOTS=2**21
STATIONS=("east","west")


def random(*tag):
    value=hashlib.sha256(repr(("OW17 six-face material daughter v1",*tag)).encode()).digest()
    return np.random.default_rng(int.from_bytes(value[:16],"big"))


def rd(x):
    return round(float(x),12)


def stock(x):
    return ((1-x)*law.SECTORS[0]+x*law.SECTORS[1])/3


def post(x,y,station,key):
    if station=="ideal":return math.sqrt(law.mismatch(stock(x),stock(y))),None
    sample=random(station,"contrast",key)
    neg=[]
    for a,b in ((x,x),(y,y),(x,y)):
        p=(1-np.trace(stock(a)@stock(b)).real)/2
        neg.append(int(sample.binomial(POST,p)))
    aa,bb,ab=neg
    return math.sqrt(max(0,min(2,(4*ab-2*aa-2*bb)/POST))),neg


def spin(edge,s):
    return law.seam_unitary(law.cell_seam_terms(tuple(i%12 for i in edge)),s)[:3,:3].real


def calibration(station,park_turn=False):
    edge=(13,21)
    def theta(x):
        return np.linalg.norm(Rotation.from_matrix(spin(edge,x*math.sqrt(2/3))).as_rotvec())
    x=brentq(lambda x:theta(x)-math.pi/8,0,1,xtol=1e-15)
    s,counts=post(0.,x,station,"pulse")
    r=spin(edge,0. if park_turn else s)
    v=Rotation.from_matrix(spin(edge,s)).as_rotvec()
    axis=v/np.linalg.norm(v);j=I[np.argmin(abs(axis))]
    v1=j-axis*(axis@j);v1/=np.linalg.norm(v1)
    v2=np.cross(axis,v1)
    rotations=[]
    for chart in (np.column_stack((axis,v1,v2)),np.column_stack((v2,axis,v1))):
        direct=chart.T@r@chart
        # A proper pi chart turn reverses the native rotation axis, hence executes its inverse.
        tracked_axis=chart.T@axis
        transverse=chart.T@v1
        flip=2*np.outer(transverse,transverse)-I
        np.testing.assert_allclose(flip@tracked_axis,-tracked_axis,atol=1e-13)
        np.testing.assert_allclose(flip@direct@flip,direct.T,atol=2e-13)
        rotations.append(np.linalg.matrix_power(direct,8))
    sf,out_counts=post(0.,1.,station,"output_clock")
    clock=spin((19,20),sf)
    g=float(np.linalg.norm(Rotation.from_matrix(clock).as_rotvec()))
    rec={"pulse_edges":[list(edge)],"mixture_fraction":rd(x),"posted_s":rd(s),"minus_AA_BB_AB":counts,
         "eight_turn_angle":rd(0. if park_turn else 8*np.linalg.norm(v)),
         "outgoing_clock_posted_s":rd(sf),"outgoing_clock_minus_AA_BB_AB":out_counts,
         "outgoing_first_triplet_gap":rd(g)}
    if station!="ideal":
        sample=random(station,"clock calibration",park_turn)
        rec["clock_fundamental_XY_plus_minus"]={}
        for n in (1,3):
            basis=[]
            for axis_mean in (math.cos(n*g),math.sin(n*g)):
                yes=int(sample.binomial(CAL_SHOTS,(1+axis_mean)/2))
                basis.append([yes,CAL_SHOTS-yes])
            rec["clock_fundamental_XY_plus_minus"][str(n)]=basis
    return rotations,g,rec


def geometry():
    board=carrier.federation(0)
    faces=[[(a+12*k) for a in f] for k in range(3) for f in ((0,1,5),(2,4,11))]
    assert all(tuple(f) in board.faces() for f in faces)
    for e in ((13,19),(19,20),(13,20),(13,21)):
        assert e in board.seams
    return {"six_faces":faces,"initial_words":["110","110","100","100","100","100"],
            "target_face":faces[2],"target":13,"bell_reference":19,"incoming_carrier":20,
            "control_load":21,"other_sites_frozen":board.n-21}


def twirl_check():
    keys=[]
    for perm in ((0,1,2),(1,2,0),(2,0,1)):
        for signs in itertools.product((-1,1),repeat=3):
            if math.prod(signs)==1:keys.append(I[:,perm]@np.diag(signs))
    for i,j in itertools.product(range(3),repeat=2):
        x=np.outer(I[i],I[j])
        np.testing.assert_allclose(sum(g@x@g.T for g in keys)/12,I*(i==j)/3,atol=1e-14)
    return len(keys)


def cross_gate(park_cross=False,sterile=False):
    """Four full 36-dimensional native output dispositions, reduced to polarization maps."""
    t=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    sig=[(np.eye(36)+t)/2,(np.eye(36)-t)/2] if not park_cross else [np.eye(36)]
    A=np.eye(6)[:,:3]
    C=A if sterile else np.eye(6)[:,3:]
    emb=np.kron(A,C)
    ops=law.pair_kraus(law.seam_kraus((1,8),0.))
    dispositions=[]
    for s,p in enumerate(sig):
        for tag,k in enumerate(ops):
            k=k@p@emb
            mass=float(np.vdot(k,k).real/9)
            if mass<1e-15:continue
            swapped=(tag==2 and not sterile)
            if not sterile:
                reduced=(np.kron(C,A) if swapped else emb).T@k
                want=(SWAP*(-1 if s else 1) if swapped else np.eye(9))
                np.testing.assert_allclose(reduced,want*(1 if park_cross else .5),atol=1e-15)
            dispositions.append({"sign":s,"exit_word":[tag//2,tag%2],"swap":swapped,"weight":mass})
    assert abs(sum(x["weight"] for x in dispositions)-1)<1e-14
    return dispositions


def bell(rotations):
    ops=[PLUS]
    for r in rotations:
        change=np.kron(r,I)
        ops.append(change.T@PLUS@change)
    cumul=np.eye(9)
    passing=[]
    for op in ops:
        cumul=op@cumul
        passing.append(float(np.vdot(cumul,cumul).real/9))
    maps={}
    for k,l in itertools.product(range(3),repeat=2):
        bra=np.kron(FOURIER[:,k],FOURIER[:,l]).conj()@cumul
        maps[k,l]=bra.reshape(3,3).T/math.sqrt(3)
    weights={kl:float(np.vdot(w,w).real/3) for kl,w in maps.items()}
    assert abs(sum(weights.values())-passing[-1])<2e-14
    return passing,maps,weights


def face_state(operators):
    rho=np.zeros((27,27),complex)
    for m in operators:
        v=np.einsum("ai,ijk->ajk",m,D).ravel()
        rho+=np.outer(v,v.conj())
    return rho/np.trace(rho).real


def tomography(rho):
    bases=[]
    for b in cat.AXES:
        op=np.kron(b,np.kron(b,b))
        p=np.diag(op.conj().T@rho@op).real.copy()
        p=np.maximum(p,0)
        p[p<1e-17]=0
        bases.append(p/p.sum())
    return bases


def material(station,condition):
    rotations,g,cal=calibration(station,condition=="parked pulse")
    cross=cross_gate(condition=="closed contact",condition=="empty donor")
    surv,w,weights=bell(rotations)
    bare=condition in ("bare donor","empty donor","closed contact")
    if bare:
        ops=[np.outer(I[i],I[j])/math.sqrt(3) for i,j in itertools.product(range(3),repeat=2)]
        if condition=="closed contact":ops=[I]
        rays={"bare":face_state(ops)}
    else:
        rays={}
        for (k,l),mat in w.items():
            if (k+l)%3:continue
            branch=([np.diag(I[j])@mat for j in range(3)] if condition=="dephased link" else [mat])
            rays[f"{k}{l}"]=face_state(branch)
    if condition in ("closed contact","empty donor"):rays={}
    finite={key:rd(np.vdot(D.ravel(),rho@D.ravel()).real) for key,rho in rays.items()}
    return {"calibration":cal,"cross_map":cross,"cross_sign_readout":"ordinary only" if condition=="closed contact" else "0=positive, 1=negative","plus_chain":list(map(rd,surv)),
            "fourier_weights":{f"{k}{l}":rd(x) for (k,l),x in weights.items()},
            "face_fidelity_by_accepted_terminal":finite},surv,weights,rays,g
