"""Measure phase and reference entanglement transported on the retained source contact."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli,signed_error
from ...row_02.acquisition import histogram,projector
from ..native_energy_transfer.__main__ import branches,references

HERE=Path(__file__).resolve().parent
SHOTS=2**22; LIMIT=4096; SEEDS=(915071,915073)
ARMS=('retained','dephased','ordinary')


def meters(m,axis,complete):
    if axis=='Z':rays=[m[:,0],m[:,1]]
    elif axis=='X':rays=[(m[:,0]+m[:,1])/math.sqrt(2),(m[:,0]-m[:,1])/math.sqrt(2)]
    elif axis=='Y':rays=[(m[:,0]+1j*m[:,1])/math.sqrt(2),(m[:,0]-1j*m[:,1])/math.sqrt(2)]
    else:raise ValueError(axis)
    effects=[projector(v) for v in rays]
    if complete:effects.append(np.eye(m.shape[0])-sum(effects))
    return effects


def outputs(rho,sector,arm):
    """rho is the source-code/idle-reference density, prior to either instrument."""
    m,_=references()[0][sector]
    if arm=='dephased':
        selectors=[np.kron(projector(np.eye(2)[:,i]),np.eye(2)) for i in (0,1)]
        rho=sum(p@rho@p for p in selectors)
    embed=np.column_stack([np.kron(np.kron(m[:,i],m[:,0]),np.eye(2)[:,r])
                           for i in (0,1) for r in (0,1)])
    state=embed@rho@embed.conj().T
    reduced=np.trace(rho.reshape(2,2,2,2),axis1=1,axis2=3)
    aa_minus=float((1-np.trace(reduced@reduced).real)/2)
    population=float(reduced[1,1].real)
    if arm=='ordinary':
        branch_ops=[law.pair_kraus(law.seam_kraus((0,1),s)) for s in (0.,math.sqrt(2))]
        weights=(1-population/2,population/2)
    else:branch_ops=branches();weights=(1.,1.)
    result=[]
    for weight,ops in zip(weights,branch_ops,strict=True):
        density=sum(np.kron(k,np.eye(2))@state@np.kron(k.conj().T,np.eye(2)) for k in ops)*weight
        result.append(np.trace(density.reshape(6,6,2,6,6,2),axis1=0,axis2=3).reshape(12,12))
    return result,aa_minus


def table(rho,sector,arm,axis,ref_axis):
    received,aa_minus=outputs(rho,sector,arm)
    m,_=references()[0][sector]
    probabilities=np.zeros((2,3,2))
    for ab,density in enumerate(received):
        for a,first in enumerate(meters(m,axis,True)):
            for b,last in enumerate(meters(np.eye(2),ref_axis,False)):
                probabilities[ab,a,b]=law.probability(density,np.kron(first,last))
    full=np.array([1-aa_minus,aa_minus])[:,None,None,None]*probabilities[None,:,:,:]
    if abs(full.sum()-1)>1e-12 or full.min() < -1e-12:raise ArithmeticError('incomplete phase instrument')
    return full


def signed(bank,joint):
    counts=np.asarray(bank['draws']).sum((0,1))
    weight=np.array([1.,-1.,0.])[:,None]*(np.array([1.,-1.])[None,:] if joint else np.ones((1,2)))
    return float((counts*weight).sum()/SHOTS)


def channel_audit():
    rng=np.random.default_rng(250917)
    residual=0.
    for sector,(m,_) in enumerate(references()[0]):
        embed=np.kron(m[:,:2],np.eye(2))
        for _ in range(4):
            v=rng.normal(size=4)+1j*rng.normal(size=4);v/=np.linalg.norm(v)
            rho=projector(v)
            ref=np.trace(rho.reshape(2,2,2,2),axis1=0,axis2=2)
            expected=(embed@rho@embed.conj().T+np.kron(projector(m[:,0]),ref))/2
            actual=sum(outputs(rho,sector,'retained')[0])
            residual=max(residual,float(np.max(abs(expected-actual))))
    if residual>2e-12:raise ArithmeticError('complete six-level channel is not half reset/half identity')
    return residual


def run():
    bell=np.array([1,0,0,1],complex)/math.sqrt(2)
    probabilities={}
    for sector in (0,1):
        for arm in ARMS:
            for axis in ('X','Y','Z'):
                probabilities[f'{sector}/{arm}/bell/{axis}']=table(projector(bell),sector,arm,axis,axis)
            for phase in (0,1):
                v=np.kron(np.array([1,(1j)**phase])/math.sqrt(2),np.array([1.,0.]))
                for axis in ('X','Y'):
                    probabilities[f'{sector}/{arm}/phase{phase}/{axis}']=table(projector(v),sector,arm,axis,'Z')
    labs=[];error=signed_error(SHOTS,LIMIT)
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        banks={k:histogram(rng,p,SHOTS) for k,p in probabilities.items()}
        summary={}
        for sector in (0,1):
            for arm,target in zip(ARMS,(5/8,3/8,1/4),strict=True):
                correlations=[signed(banks[f'{sector}/{arm}/bell/{axis}'],True) for axis in ('X','Y','Z')]
                zz=np.asarray(banks[f'{sector}/{arm}/bell/Z']['draws']).sum((0,1))
                code_probability=float(zz[:2,:].sum()/SHOTS)
                fidelity=(code_probability+correlations[0]-correlations[1]+correlations[2])/4
                interval=[fidelity-3*error/4,fidelity+3*error/4]
                if not interval[0]<target<interval[1] or (arm=='retained')!=(interval[0]>.5):
                    raise ArithmeticError('Bell-reference witness or dephasing control unresolved')
                phases={}
                for phase in (0,1):
                    values=[signed(banks[f'{sector}/{arm}/phase{phase}/{axis}'],False) for axis in ('X','Y')]
                    expected=[.5*(1-phase),.5*phase] if arm=='retained' else [0.,0.]
                    if max(abs(a-b) for a,b in zip(values,expected,strict=True))>error:raise ArithmeticError('receiving phase gate missed')
                    phases[str(phase)]={'XY_means':values,'simultaneous_radius_99':error}
                summary[f'{sector}/{arm}']={'XX_YY_ZZ':correlations,'receiver_code_probability':code_probability,'bell_fidelity':fidelity,'fidelity_interval_99':interval,'phase_readings':phases}
        labs.append({'seed':seed,'complete_AA_AB_receiver_reference_banks':banks,'summary':summary})
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',Path(law.__file__),HERE.parent/'native_energy_transfer/__main__.py']
    residual=channel_audit()
    return {'schema':'oph.mv.same_sector_phase_transport.v1','shots_per_bank':SHOTS,'labs':labs,
            'full_channel_identity_max_residual':residual,'full_channel_identity_residual_scientific':f'{residual:.6e}',
            'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'prediction':{'receiver_channel':'half input plus half reset to same-sector ground','reference_Bell_fidelity':5/8,'separable_ceiling':1/2},
            'scope':'Unconditional receiving quantum phase and reference-entanglement transport on the same-sector retained contact; no mass shell or physical electric-current attachment.'}


if __name__=='__main__':run_cli(__file__,run)
