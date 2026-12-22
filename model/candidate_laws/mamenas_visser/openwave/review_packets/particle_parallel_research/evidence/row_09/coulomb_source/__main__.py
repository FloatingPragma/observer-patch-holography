"""Read the native Coulomb-source marker on an actually received clock excitation."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli
from ...row_02.acquisition import histogram,projector
from ...row_20.experiment import clock,observe,service
from ..native_energy_transfer.__main__ import branches,instrument,references

HERE=Path(__file__).resolve().parent
EDGE=(0,1); SHOTS=2**28; CAL=2**30; LIMIT=4096; SEEDS=(915091,915103)
SWAP=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)


def selected_density(sector,arm):
    m,_=references()[0][sector]
    if arm=='standard':return projector(np.eye(6)[:,3*(1-sector)]),1.
    population=0. if arm=='host' else 1.
    initial=np.kron(math.sqrt(1-population)*m[:,0]+math.sqrt(population)*m[:,1],m[:,0])
    if arm=='ordinary':
        # The complete source record table proves no source-cooling/receiving-rise event.
        if instrument(sector,1.,False)[:,0,1].sum()>1e-13:raise ArithmeticError('ordinary control emitted')
        return np.zeros((6,6),complex),0.
    density=sum(law.channel(ops,projector(initial)) for ops in branches())
    receiving_level=0 if arm=='host' else 1
    select=np.kron(projector(m[:,0]),projector(m[:,receiving_level]))
    selected=select@density@select
    received=np.trace(selected.reshape(6,6,6,6),axis1=0,axis2=2)
    probability=float(np.trace(received).real)
    if abs(probability-(1. if arm=='host' else .5))>1e-12:raise ArithmeticError('source event changed')
    return received/probability,probability


def assay(density,probe_sector,turn=True):
    waiting,meters=clock(EDGE,0)
    clocks=[observe(meters,law.channel(service(EDGE,s if turn else 0),waiting))[0] for s in (0,1)]
    table=np.zeros((3,2,3))
    for axis in range(3):
        probe=projector(np.eye(6)[:,3*probe_sector+axis])
        pair=np.kron(density,probe)
        for j,sign in enumerate((1,-1)):
            chance=float(np.trace((np.eye(36)+sign*SWAP)/2@pair).real)
            table[axis,j]=chance*clocks[j]/3
    if abs(table.sum()-1)>1e-12 or table.min() < -1e-12:raise ArithmeticError('incomplete charge assay')
    return table


def interval(yes,n):
    radius=math.sqrt(math.log(2*LIMIT/.01)/(2*n))
    return [max(0.,yes/n-radius),min(1.,yes/n+radius)]


def source_read(banks,gain):
    sign_intervals=[];dark_intervals=[]
    for bank in banks:
        counts=np.asarray(bank['draws']);n=int(counts[32:].sum())
        # 32 complete unassayed source bins, then source-AB/axis/probe-AB/clock.
        selected=counts[32:].reshape(2,3,2,3).sum(0)
        if n==0:return None
        sign_intervals.append(interval(int(selected[:,1,:].sum()),n))
        dark_intervals.append(interval(int(selected[:,:,1].sum()),n))
    def decoded(reads,scale):
        diff=[reads[0][0]-reads[1][1],reads[0][1]-reads[1][0]]
        endpoints=[.5+3*x/g for x in diff for g in scale]
        return [min(endpoints),max(endpoints)]
    return {'from_signs_99':decoded(sign_intervals,[1.,1.]),'from_clock_99':decoded(dark_intervals,gain)}


def run():
    refs=references()[0]; probabilities={}
    for b in (0,1):
        for arm in ('emitted','host','standard','ordinary'):
            density,admission=selected_density(b,arm)
            source=instrument(b,0. if arm=='host' else 1.,arm!='ordinary')
            if arm=='standard':
                source=np.zeros((2,4,4));selected_signs=np.array([1.,0.])
            else:
                source=source.copy();level=0 if arm=='host' else 1
                selected_signs=source[:,0,level].copy();source[:,0,level]=0.
            probabilities[b,arm]=[np.r_[source.ravel(),
                (selected_signs[:,None,None,None]*assay(density,t)[None,:,:,:]).ravel()]
                if admission else np.r_[source.ravel(),np.zeros(36)] for t in (0,1)]
    waiting,meters=clock(EDGE,0)
    calibrated=[observe(meters,law.channel(service(EDGE,s),waiting))[0] for s in (0,1)]
    gain=float(calibrated[1][1]-calibrated[0][1])
    if gain<.1:raise ArithmeticError('native Ramsey clock gain unresolved')
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        cals=[histogram(rng,p,CAL) for p in calibrated]
        intervals=[interval(row['draws'][1],CAL) for row in cals]
        gain_interval=[intervals[1][0]-intervals[0][1],intervals[1][1]-intervals[0][0]]
        panels={}
        for b in (0,1):
            rows={}
            for arm in ('emitted','host','standard','ordinary'):
                banks=[histogram(rng,p,SHOTS) for p in probabilities[b,arm]]
                rows[arm]={'banks_by_probe_sector':banks,'marker':source_read(banks,gain_interval)}
            for reader in ('from_signs_99','from_clock_99'):
                e,h,s=(rows[a]['marker'][reader] for a in ('emitted','host','standard'))
                excess=[e[0]-h[1],e[1]-h[0]]
                standard=[s[0]-h[1],s[1]-h[0]]
                target=1-2*b
                if not excess[0]<0<excess[1] or not standard[0]<target<standard[1] or standard[0]<=0<=standard[1]:
                    raise ArithmeticError('source difference or unit standard unresolved')
                rows['excess_'+reader]=excess;rows['standard_'+reader]=standard
            panels[str(b)]=rows
        labs.append({'seed':seed,'idle_active_clock':cals,'gain_interval_99':gain_interval,'sectors':panels})
    residual=max(float(np.max(abs(assay(projector(m[:,0]),t).sum(0)-assay(projector(m[:,1]),t).sum(0))))
                 for m,_ in refs for t in (0,1))
    disabled=assay(projector(refs[0][0][:,1]),0,False)
    if residual>1e-12 or disabled[:,:,1].sum()>1e-12:raise ArithmeticError('host comparison or disabled-turn control failed')
    paths=[HERE/'DESIGN.md',Path(law.__file__),HERE/'__main__.py',HERE.parent/'native_energy_transfer/__main__.py']
    return {'schema':'oph.mv.same_excitation_coulomb_source.v1','shots_per_bank':SHOTS,'calibration_shots':CAL,
            'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'native_clock_dark_gain':gain,'same_sector_host_excess_probability_residual':residual,
            'same_sector_host_residual_scientific':f'{residual:.6e}',
            'bank_bins':'32 unassayed source bins [sourceAB,sourceLevel,receiverLevel], then36 selected bins [sourceAB,probeAxis,probeAB,clockX]. Source levels: ground,excited,upper,other sector; signs plus,minus; clock plus,minus,outside.',
            'turn_disabled_dark_probability':float(disabled[:,:,1].sum()),'labs':labs,
            'closed_antecedent':'The received excitation and same-sector host have identical isotropic marker and Ramsey marginals in the native finite-cell Coulomb-source dictionary; recorded probe-axis responses can distinguish their polarization.',
            'scope':'Finite native Coulomb-source dictionary; physical electromagnetic force and same-excitation light mass are not inferred.'}


if __name__=='__main__':run_cli(__file__,run)
