"""Compare actual internal-clock and complete phase-generator records."""
from hashlib import sha256
import math
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag,expm

from ...clock_readout import run_cli,signed_error
from ...row_02.acquisition import histogram
from ...row_30.native_record.routing import evolve,route
from ..emission_flight.__main__ import flight_coin
from ..emission_flight.source import source_and_split

HERE=Path(__file__).resolve().parent
SHOTS=2**24
SEEDS=(924101,924113)
STOPS=(0,1,2)


def system(level):
    guide=route(level);n=len(guide['cells'])
    coin,phases,gamma=flight_coin(math.sqrt(2))
    mu=sum(phases)/2
    internal=np.kron(np.eye(n),np.array([[1.5,-.5],[-.5,1.5]])*gamma)
    blocks=[];periods=[]
    for w in range(n):
        q=2*math.pi*w/n
        u=np.diag([np.exp(-1j*q),np.exp(1j*q)])@coin
        v=np.exp(1j*mu)*u
        epsilon=math.acos(float(np.clip(np.trace(v).real/2,-1,1)))
        axis=(v-v.conj().T)/(2j*math.sin(epsilon))
        generator=mu*np.eye(2)-epsilon*axis
        if max(np.max(abs(generator-generator.conj().T)),np.max(abs(expm(-1j*generator)-u)))>2e-12:
            raise ArithmeticError('phase-generator reconstruction failed')
        blocks.append(generator);periods.append(u)
    fourier=np.exp(2j*np.pi*np.outer(np.arange(n),np.arange(n))/n)/math.sqrt(n)
    transform=np.kron(fourier,np.eye(2))
    generator=transform@block_diag(*blocks)@transform.conj().T
    predicted=transform@block_diag(*periods)@transform.conj().T
    actual=np.column_stack([4*evolve(np.eye(2*n)[:,i].reshape(n,2),coin,guide).ravel() for i in range(2*n)])
    rest_residual=float(np.max(abs(blocks[0]-internal[:2,:2])))
    unitarity=float(np.max(abs(actual.conj().T@actual-np.eye(2*n))))
    intertwiner=float(np.max(abs(actual-predicted)))
    commute=float(np.max(abs(actual.conj().T@generator@actual-generator)))
    internal_change=float(np.linalg.norm(actual.conj().T@internal@actual-internal,ord=2))
    mutation=np.eye(2*n,dtype=complex);mutation[0,0]=-1
    changed=mutation@actual
    mutation_residual=float(np.max(abs(changed.conj().T@generator@changed-generator)))
    if max(rest_residual,unitarity,intertwiner,commute)>2e-12 or min(internal_change,mutation_residual)<.1:
        raise ArithmeticError('complete-guide or sensitivity audit failed')
    return guide,gamma,internal,generator,actual,{
        'size':n,'native_period_to_fourier_residual':intertwiner,'unitarity_residual':unitarity,
        'standing_generator_to_internal_dial_residual':rest_residual,
        'complete_generator_conservation_residual':commute,'internal_dial_change_operator_norm':internal_change,
        'position_phase_mutation_conservation_residual':mutation_residual,
        'residual_scientific':{'native_period_to_fourier':f'{intertwiner:.6e}',
            'unitarity':f'{unitarity:.6e}','complete_generator_conservation':f'{commute:.6e}'},
        'physical_energy_identification':'Not asserted by this spectral reconstruction.'}


def disposition(guide,stop,moving,parked):
    wire=math.exp(guide['primitives']*math.log1p(-2**-20));divider=timeout=0.
    for _ in range(stop):
        divider+=.75*moving
        timeout+=(1-wire)*(parked+.25*moving)
        divider+=wire*.25*.75*moving
        moving*=wire/16;parked*=wire
    return moving,parked,divider,timeout


def run():
    _,source,source_signs=source_and_split('hot')
    start_moving,start_parked=np.diag(source).real
    no_emission=1-float(np.trace(source).real)
    systems=[system(level) for level in range(3)]
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed);panels=[]
        for guide,gamma,internal,generator,u,audit in systems:
            n=audit['size'];initial=np.zeros(2*n,complex);initial[:2]=1/math.sqrt(2)
            energies,basis=np.linalg.eigh(generator)
            banks={};summaries={};state=initial
            initial_spectrum=abs(basis.conj().T@state)**2
            for stop in STOPS:
                moved,parked,divider,timeout=disposition(guide,stop,start_moving,start_parked)
                ef=state.reshape(n,2)@np.array([[1,1],[1,-1]])/math.sqrt(2)
                rung=np.array([np.sum(abs(ef[:,0])**2),np.sum(abs(ef[:,1])**2)])
                spectrum=abs(basis.conj().T@state)**2
                if np.max(abs(spectrum-initial_spectrum))>2e-12:
                    raise ArithmeticError('spectral distribution changed')
                for reader,probabilities,values in (
                    ('internal',rung,[gamma,2*gamma]),('complete_generator',spectrum,energies.tolist())):
                    # Four source-sign/splitter-sign paths have identical
                    # moving and parked populations. Preserve their labels.
                    path=np.r_[moved*probabilities,parked,divider,timeout]/4
                    full=np.r_[np.tile(path,4),no_emission/2,no_emission/2]
                    bank=histogram(rng,full,SHOTS);banks[f'{stop}/{reader}']=bank
                    counts=np.array(bank['draws'][:-2]).reshape(4,-1)[:,:len(values)].sum(0)
                    admitted=int(counts.sum())
                    point=float(np.dot(counts,values)/admitted)
                    radius=(max(values)-min(values))*signed_error(admitted,8192)/2
                    interval=[point-radius,point+radius]
                    expected=float(np.dot(probabilities,values))
                    if not interval[0]<=expected<=interval[1]:
                        raise ArithmeticError('conditional spectral mean missed')
                    summaries[f'{stop}/{reader}']={'moving_admissions':admitted,'original_starts':SHOTS,
                        'mean':point,'mean_interval_99':interval,'computed_conditional_mean':expected}
                state=u@state
            panels.append({'cells':guide['board'].cells,'size':n,'internal_gap':gamma,
                           'complete_generator_labels':energies.tolist(),'banks':banks,'summary':summaries})
        labs.append({'seed':seed,'panels':panels})
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',HERE.parent/'emission_flight/__main__.py',
           HERE.parent/'emission_flight/source.py',HERE.parent/'native_energy_transfer/__main__.py',
           HERE.parents[1]/'row_30/native_record/routing.py',HERE.parents[1]/'clock_readout.py',
           HERE.parents[1]/'row_02/acquisition.py',HERE.parents[2]/'candidate.py']
    return {'schema':'oph.mv.complete_guide_generator.v1','shots_per_bank':SHOTS,
        'source_signs':source_signs,'operator_audits':[s[-1] for s in systems],'labs':labs,
        'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
        'result':'The admitted native guide conserves its complete spectral generator while the internal population dial changes. Internal drift alone does not identify net apparatus work.',
        'boundary':'Neither spectral conservation nor a chosen logarithm identifies physical energy or the physical/proper-time parameter.'}


if __name__=='__main__':run_cli(__file__,run)
