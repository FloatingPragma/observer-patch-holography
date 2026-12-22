"""Native retained routing and the endpoint clock/store instruments."""
from functools import cache
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators
from ...row_09.__main__ import frame

EYE = np.eye(36)
SWAP = EYE.reshape(6,6,36).swapaxes(0,1).reshape(36,36)
TAU = law.SECTORS[0]/3
SOURCES = {"trace":np.eye(3)/math.sqrt(3),"cyclic":np.roll(np.eye(3),1,axis=0)/math.sqrt(3)}


def audit_moves(labels):
    """Certify the full map on 3x3 matrix units and an arbitrary spectator by linearity."""
    err, checks = 0.,0
    for a,b in labels:
        for active in (False,True):
            local=sum(operators(a,b,int(active)))
            pair=np.kron(local,local)
            for sign in (1,-1):
                branch=pair@((EYE+sign*SWAP)/2)
                for i,j in np.ndindex(3,3):
                    unit=np.zeros((6,6),complex)
                    unit[i+3,j+3]=1.
                    rot=local@unit@local.conj().T
                    for oldfirst in (False,True):
                        rho=np.kron(unit,TAU) if oldfirst else np.kron(TAU,unit)
                        out=branch@rho@branch.conj().T
                        for markfirst in (False,True):
                            mask=np.kron(law.SECTORS[int(markfirst)],law.SECTORS[int(not markfirst)]).diagonal()
                            actual=out*mask[:,None]*mask[None,:]
                            wanted=(np.kron(rot,TAU) if markfirst else np.kron(TAU,rot))/4
                            err=max(err,float(np.max(abs(actual-wanted))))
                            checks+=1
    if err>3e-13:raise ArithmeticError("a host record depends on the transported matrix unit")
    return {"oriented_port_labels":len(labels),"matrix_unit_output_checks":checks,"max_error":err}


@cache
def plate(edge):
    """Local sign and matter/store level effects, cold input, from native six-level operations."""
    m=frame(edge,1)
    clock=sum(law.seam_kraus(edge,math.sqrt(2)))[3:,3:]
    phase=-np.angle(np.diag(m.conj().T@clock@m))
    order=np.argsort(phase)
    m=m[:,order]
    energy=phase[order]-phase.min()
    g=m[:,0]
    input_columns=np.kron(np.eye(3),g[:,None])
    gas=np.kron(m,m)
    swap=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    ops=[]
    total=np.kron(m@np.diag(energy)@m.conj().T,np.eye(3))+np.kron(np.eye(3),m@np.diag(energy)@m.conj().T)
    km=[]
    for sign in (1,-1):
        turn=np.eye(3) if sign==1 else clock
        k=np.kron(turn,turn)@(np.eye(9)+sign*swap)/2
        km.append(k)
        ops.append(gas.conj().T@k@input_columns)
    kerr=max(np.max(abs(k@total-total@k)) for k in km)
    err=max(float(kerr),float(np.max(abs(sum(k.conj().T@k for k in km)-np.eye(9)))),
            float(np.max(abs(m.conj().T@clock@m-np.diag(np.diag(m.conj().T@clock@m))))),
            abs(float(energy[2]-2*energy[1])))
    if err>2e-12:raise ArithmeticError("nonpassive local plate")
    return np.vstack(ops),energy,m,err


def table(left,right,source,cut=False):
    a=plate(left)[0];b=plate(right)[0]
    am=a@source@b.T
    out=abs(am.reshape(2,3,3,2,3,3))**2
    if cut:
        reduced=out.sum(axis=(2,5))
        out=np.zeros_like(out)
        out[:,:,0,:,:,0]=reduced
    if abs(out.sum()-1)>1e-12:raise ArithmeticError("incomplete colour plate")
    return np.maximum(out,0)


def sector_energies(board,site):
    edge=internal_edge(board,site)
    vals=[]
    turn=sum(law.seam_kraus(edge,math.sqrt(2)))
    for s in (0,1):
        m=frame(edge,s)
        phases=np.sort(-np.angle(np.diag(m.conj().T@turn[3*s:3*s+3,3*s:3*s+3]@m)))
        vals.append(phases-phases[0])
    return vals


def internal_edge(board,site):
    return (site%12,min(x%12 for x in board.neighbours[site] if x//12==site//12))


def hop_trace(rng,route):
    outcomes=[]
    for a,b in zip(route[1:-1],route[2:]):
        rows=[]
        for _ in range(20):
            aa,bb=(1 if z<2/3 else -1 for z in rng.random(2))
            ab=1-2*int(rng.integers(2))
            moved=bool(rng.integers(2))
            active=(aa+bb-2*ab)>0
            rows.append([aa,bb,ab,int(active),int(moved)])
            if moved:break
        outcomes.append(rows)
        if not moved:return outcomes,False
    return outcomes,True
