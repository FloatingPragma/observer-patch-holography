"""Measure a source-linked neutral energy transfer on a native retained contact."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read, run_cli, signed_error
from ...row_02.acquisition import analyzers, histogram, projector
from ..__main__ import frame

HERE=Path(__file__).resolve().parent
EDGE=(0,1)
SHOTS=2**22
RAMSEY=2**26
SEEDS=(914031,914047)


def references():
    """Fixed, calibrated rays; the matrix spectrum only audits their phase order."""
    w=sum(law.seam_kraus(EDGE,math.sqrt(2)))
    blocks=[];energy=np.zeros((6,6),complex)
    for b in (0,1):
        m=np.pad(frame(EDGE,b),((3*b,3*(1-b)),(0,0)))
        diagonal=m.conj().T@w@m
        if np.max(abs(diagonal-np.diag(np.diag(diagonal))))>1e-13:
            raise ArithmeticError('calibrated rays are not the seam clock modes')
        frequencies=-np.angle(np.diag(diagonal))
        order=np.argsort(frequencies)
        m=m[:,order]
        levels=frequencies[order]-min(frequencies)
        energy+=m@np.diag(levels)@m.conj().T
        blocks.append((m,levels))
    return blocks,energy


def branches(turn_enabled=True):
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    return [[k@(np.eye(36)+sign*swap)/2
             for k in law.pair_kraus(law.seam_kraus(EDGE,0. if sign==1 or not turn_enabled else math.sqrt(2)))]
            for sign in (1,-1)]


def instrument(sector,p,retained,turn_enabled=True,dephase_source=False):
    (m,levels)=references()[0][sector]
    v=np.kron(math.sqrt(1-p)*m[:,0]+math.sqrt(p)*m[:,1],m[:,0])
    rho=projector(v)
    if dephase_source:
        rho=(1-p)*projector(np.kron(m[:,0],m[:,0]))+p*projector(np.kron(m[:,1],m[:,0]))
    effects=[projector(m[:,i]) for i in range(3)]+[law.SECTORS[1-sector]]
    out=np.zeros((2,4,4))
    if retained:
        densities=[law.channel(ops,rho) for ops in branches(turn_enabled)]
    else:
        densities=[weight*law.channel(law.pair_kraus(law.seam_kraus(EDGE,s)),rho)
                   for weight,s in ((1-p/2,0.),(p/2,math.sqrt(2)))]
    for sign,density in enumerate(densities):
        for i,a in enumerate(effects):
            for j,b in enumerate(effects):
                out[sign,i,j]=law.probability(density,np.kron(a,b))
    if out.min() < -2e-13 or abs(out.sum()-1)>2e-13:
        raise ArithmeticError('an event disposition is missing')
    return out


def operator_audit():
    _,h=references()
    energy=np.kron(h,np.eye(6))+np.kron(np.eye(6),h)
    charge=np.kron(law.SECTORS[1],np.eye(6))+np.kron(np.eye(6),law.SECTORS[1])
    ops=[k for sign in branches() for k in sign]
    complete=np.max(abs(sum(k.conj().T@k for k in ops)-np.eye(36)))
    e=max(float(np.max(abs(energy@k-k@energy))) for k in ops)
    q=max(float(np.max(abs(charge@k-k@charge))) for k in ops)
    flip=np.kron(np.eye(6)[[3,1,2,0,4,5]],np.eye(6))
    mutation=float(np.max(abs(charge@flip-flip@charge)))
    if max(complete,e,q)>2e-12 or mutation<.9:
        raise ArithmeticError('the passive-contact energy/charge premise failed')
    return {'complete_instrument_residual':float(complete),'max_energy_commutator':e,
            'max_sector_charge_commutator':q,'charge_mutation_residual':mutation}


def gap_read(rng,m):
    density=projector((m[:,0]+m[:,1])/math.sqrt(2))
    out=law.channel(law.seam_kraus(EDGE,math.sqrt(2)),density)
    banks={name:histogram(rng,[law.probability(out,e) for e in analyzers(m[:,0],m[:,1],name)],RAMSEY)
           for name in ('X','Y')}
    phase=angle_read(banks,4096)
    interval=[-phase[1],-phase[0]]
    if interval[0]<=0:raise ArithmeticError('the positive clock gap is unresolved')
    return {'banks':banks,'positive_gap_interval_99':interval}


def run():
    """Computed complete laws and simulated observer draws for a native precursor."""
    refs,_=references()
    probabilities={f'{b}_{p}_{arm}':instrument(b,p,arm!='ordinary',arm!='turn_disabled',arm=='dephased')
                   for b in (0,1) for p in (0.,.25,1.)
                   for arm in ('retained','ordinary','turn_disabled','dephased')}
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        gaps=[gap_read(rng,m) for m,levels in refs]
        for read,(_,levels) in zip(gaps,refs,strict=True):
            if not read['positive_gap_interval_99'][0] < levels[1] < read['positive_gap_interval_99'][1]:
                raise ArithmeticError('the clock calibration missed its native gap')
        banks={};summary={}
        for key,p in probabilities.items():
            population=float(key.split('_')[1])
            aa_minus=population*(1-population) if key.endswith('_dephased') else 0.
            full=histogram(rng,np.array([1-aa_minus,aa_minus])[:,None,None,None]*p[None,:,:,:],SHOTS)
            bank={'probability':np.asarray(full['probability']).sum(0).tolist(),
                  'draws':np.asarray(full['draws']).sum(0).tolist(),
                  'aa_by_ab_by_source_receiver':full,'bb_sign_probability':[1.,0.]}
            banks[key]=bank
            c=np.asarray(bank['draws']);n=int(c[:,0,1].sum())
            fraction=n/SHOTS;error=signed_error(SHOTS,4096)/2
            interval=[max(0.,fraction-error),min(1.,fraction+error)]
            summary[key]={'source_ground_receiver_excited':n,'original_starts':SHOTS,
                'joint_probability_interval_99':interval}
        labs.append({'seed':seed,'gap_calibrations':gaps,'complete_sign_source_receiver_banks':banks,
                     'summary':summary})
    summary={}
    for b,(m,levels) in enumerate(refs):
        native=probabilities[f'{b}_1.0_retained'][:,0,1].sum()
        ordinary=probabilities[f'{b}_1.0_ordinary'][:,0,1].sum()
        disabled=probabilities[f'{b}_1.0_turn_disabled'][:,0,1].sum()
        for p in (0.,.25,1.):
            if np.max(abs(probabilities[f'{b}_{p}_retained']-probabilities[f'{b}_{p}_dephased']))>2e-13:
                raise ArithmeticError('dephased source unexpectedly changes the complete level law')
        if abs(native-.5)>2e-13 or abs(ordinary)>2e-13 or abs(disabled-.5)>2e-13:
            raise ArithmeticError('source-linked production is not distinguished')
        summary[str(b)]={'native_clock_gap':float(levels[1]),
            'retained_hot_source_joint_probability':float(native),
            'cold_source_joint_probability':float(probabilities[f'{b}_0.0_retained'][:,0,1].sum()),
            'ordinary_hot_source_joint_probability':float(ordinary),
            'repair_turn_disabled_hot_source_joint_probability':float(disabled),
            'receiver_energy_gain_on_selected_event':float(levels[1]),
            'receiver_excess_sector_charge':0.}
    return {'schema':'oph.mv.native_neutral_transfer.v1','law_sha256':sha256(Path(law.__file__).read_bytes()).hexdigest(),
        'protocol_sha256':sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
        'summary':summary,'full_pair_operator_audit':operator_audit(),'labs':labs,
        'execution':'Finite native pair matrices and complete seeded draws from their calculated laws.',
        'transport_mechanism':'Retention of cross-SWAP comparison outputs; disabling the repair turn preserves the level-transfer law.',
        'coherence_scope':'Dephasing source g/e coherence preserves the complete AB-sign/source/receiver level table. AA distinguishes the preparations at intermediate populations. Level readers also admit incoherent energy hopping.',
        'premise_closed':'Source cooling, positive receiving clock-energy gain and zero excess of the conserved sector charge on this same retained native contact.',
        'additional_physical_interface':'A physical energy/current and light-mass theorem for this emitted excitation; no bath-to-neutrino map or absolute rest-mass identification is inferred from the transition alone.'}


if __name__=='__main__':run_cli(__file__,run)
