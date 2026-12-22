"""Acquire the whole marked qutrit on native seams, with a separate one-edge fringe."""
from functools import cache
import math

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.spatial.transform import Rotation
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from model.experiments.mamenas_visser_formation.reference import operators
from ..clock_readout import run_cli

PATH = (0,1,82,72,73)
N = 2**24
TAIL = .01/(2*32768)
SEEDS = (841211,841223)
BELL = np.eye(3,dtype=complex)/math.sqrt(3)
X = np.zeros((6,6),dtype=complex)
X[:3,:3] = np.eye(3)
P = [X,np.eye(6)-X]


def bases():
    w = np.exp(2j*np.pi/3)
    j,k = np.indices((3,3))
    return [np.eye(3,dtype=complex)]+[w**((a*j*j+k*j)%3)/math.sqrt(3) for a in range(3)]


def interval(k,n):
    if n==0:
        return None
    return [k/n, 0. if k==0 else float(beta.ppf(TAIL,k,n-k+1)),
            1. if k==n else float(beta.isf(TAIL,k+1,n-k))]


def sample(rng,weights):
    p=np.asarray(weights,float)
    if abs(p.sum()-1)>2e-13 or p.min() < -1e-14:
        raise ValueError("incomplete instrument")
    p=np.maximum(p,0)
    return rng.multinomial(N,p.ravel()/p.sum()).reshape(p.shape)


@cache
def spin(edge, sign):
    a,b = [k%12 for k in edge]
    ops = operators(a,b,int(sign=="-"))
    return ops[1][3:,3:]


@cache
def receiver_frame(edge, sign):
    # Independently reconstructed from the conjugate material's two port vectors.
    a,b = [k%12 for k in edge]
    x,y = law.port_vectors()[1][[a,b]]
    s = math.sqrt(2) if sign=="-" else 0.
    axis=-law.THETA*(s*(x+y)/4+s*s*np.cross(x,y)/8)
    return Rotation.from_rotvec(axis).as_matrix()


def full_return(psi, sign):
    # Tensor order: departure stock, new receiving stock, untouched reference.
    original=np.zeros((6,6,3),dtype=complex)
    original[3:,0,:]=psi
    s=1 if sign=="+" else -1
    return (original+s*original.swapaxes(0,1))/2


def branches(hops, arm):
    pending=[("",BELL,np.eye(3))]
    finished=[]
    for step in range(hops):
        edge=PATH[step:step+2]
        nxt=[]
        for word,psi,frame in pending:
            for sign in "+-":
                key=word+sign
                rotation=spin(edge,sign)
                fix=receiver_frame(edge,sign)@frame
                if arm=="delivered":
                    # The sacrificial cross pair has the same signs. The tagged
                    # qutrit and its reference remain on the originally delivered carrier.
                    finished.append((key,step,rotation@psi/math.sqrt(2),fix))
                    continue
                post=full_return(psi,sign)
                stayed=rotation@post[3:,0,:]
                moved=rotation@post[0,3:,:]
                finished.append((key,step,stayed,fix))
                if step+1==hops:
                    finished.append((key,hops,moved,fix))
                else:
                    nxt.append((key,moved,fix))
        pending=nxt
    if hops==0:
        finished=pending
        return [("",0,BELL,np.eye(3))]
    return finished


def acquisition(hops, arm, rng):
    history=branches(hops,arm)
    rows=[{"word":w,"reached":pos,"site":PATH[pos],"arrival":pos==hops}
          for w,pos,_,_ in history]
    basis_banks=[]
    for basis in bases():
        chunks=[]
        for (_,pos,psi,fix) in history:
            mass=float(np.vdot(psi,psi).real)
            if pos<hops:
                chunks.append(np.array([mass]))
            elif arm=="erase":
                # Trace out the arrived marked qutrit and re-prepare I/3. Its
                # marginal reference is I/3 throughout this maximally entangled assay.
                chunks.append(np.full(9,mass/9))
            else:
                receiver=basis if arm=="uncompensated" else fix@basis
                amp=receiver.conj().T@psi@basis
                chunks.append((abs(amp)**2).ravel())
        draws=sample(rng,np.concatenate(chunks))
        cursor=0
        reading=[]
        equal=arrivals=0
        for row,chunk in zip(rows,chunks,strict=True):
            k=len(chunk)
            c=draws[cursor:cursor+k]
            cursor+=k
            if row["arrival"]:
                matrix=c.reshape(3,3)
                equal+=int(np.trace(matrix))
                arrivals+=int(matrix.sum())
                reading.append(matrix.tolist())
            else:
                reading.append(int(c[0]))
        basis_banks.append({"history_counts":reading,"arrivals":arrivals,
                            "matched":equal,"matched_given_arrival":interval(equal,arrivals)})
    total=sum(b["arrivals"] for b in basis_banks)
    arrivals=interval(total,4*N)
    same=[b["matched_given_arrival"] for b in basis_banks]
    fidelity=([max(0.,min(1.,(sum(row[k] for row in same)-1)/3)) for k in range(3)]
              if all(same) else None)
    # A complete cross word, with a separate count for each first stalled address,
    # is preserved even for a native delivery that never moves.
    return {"history":rows, "basis_banks":basis_banks,
            "unconditioned_arrivals":arrivals,"arrived_reference_fidelity":fidelity}


def project_swap(psi, sign):
    return (psi+sign*psi.swapaxes(0,1))/2


def single_fringe(phi, arm):
    original=np.zeros((6,6,3),dtype=complex)
    original[3:,0,:]=BELL
    phase=np.eye(6,dtype=complex)+(np.exp(1j*phi)-1)*P[1]
    out=np.zeros((2,2))
    for i,s in enumerate((1,-1)):
        psi=np.einsum("ia,abr->ibr",phase,project_swap(original,s))
        if arm=="which_site":
            after=[np.einsum("ia,abr->ibr",m,psi) for m in P]
        elif arm=="ordinary_pair_service":
            local=operators(0,1,i)
            after=[np.einsum("ia,jb,abr->ijr",a,b,psi) for a in local for b in local]
        else:
            after=[psi]
        for j,t in enumerate((1,-1)):
            out[i,j]=sum(float(np.linalg.norm(project_swap(v,t))**2) for v in after)
    return out


def fringe(rng):
    phases={}
    for phi,label in ((0.,"0"),(np.pi/2,"pi/2"),(np.pi,"pi")):
        # Coherent two-sector phase standard, measured on fresh interference operands.
        standard=np.array([1,np.exp(1j*phi)])/math.sqrt(2)
        ref={}
        for name,basis in (("X",[1,1]),("Y",[1,1j])):
            yes=abs(np.vdot(np.array(basis)/math.sqrt(2),standard))**2
            d=sample(rng,[yes,max(0,1-yes)]).tolist()
            ref[name]={"draws":d,"plus_rate":interval(d[0],N)}
        panels={}
        for arm in ("retained_unread","which_site","ordinary_pair_service"):
            tab=sample(rng,single_fringe(phi,arm))
            panels[arm]={"first_by_second_sign":tab.tolist(),
                         "agree":interval(int(np.trace(tab)),N)}
        phases[label]={"local_phase_reference":ref,"second_swap":panels}
    return phases


def run():
    """Measure the quiescent starts, successful transfers and which-site fringes."""
    b=federation(0)
    d=shortest_path(b.adjacency(),indices=0,unweighted=True).astype(int)
    if d[list(PATH)].tolist()!=list(range(5)):
        raise ValueError("path fails held graph-distance condition")
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        propagation={"0":{"source":acquisition(0,"retained",rng)}}
        for hops in range(1,5):
            propagation[str(hops)]={name:acquisition(hops,name,rng)
                                    for name in ("retained","erase","delivered")}
        propagation["4"]["uncompensated"]=acquisition(4,"uncompensated",rng)
        # The reduced tagged stock at a successful hop is I/3. Opposite sectors
        # give a fair crossed sign. The idle blank has positive self-SWAP.
        self_banks={"AA_mixed_triplet":sample(rng,[2/3,1/3]).tolist(),
                    "BB_pure_blank":sample(rng,[1,0]).tolist(),
                    "AB_opposite":sample(rng,[.5,.5]).tolist()}
        labs.append({"seed":seed,"independent_native_booking_stocks":self_banks,
                     "propagation":propagation,"fringe":fringe(rng)})
    summary=[{str(k):{a:{"arrival":v["unconditioned_arrivals"],
                         "fidelity":v["arrived_reference_fidelity"]}
                     for a,v in lab["propagation"][str(k)].items()}
             for k in range(5)} for lab in labs]
    return {"schema":"oph.mv.openwave.serviced-qutrit.v1","path":list(PATH),
            "graph_distances":d[list(PATH)].tolist(),"shots_per_basis_or_fringe":N,
            "confidence_family":32768,"history_words":"+ and - are raw cross-SWAP signs",
            "local_spin_turn_frobenius_distance_from_idle":[float(np.linalg.norm(spin(e,"-")-np.eye(3)))
                                                             for e in zip(PATH[:-1],PATH[1:])],
            "summary":summary,"labs":labs}


if __name__=="__main__":
    run_cli(__file__, run)

