"""Calibrate registered native fractional service against independent material hands."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read,run_cli,signed_error
from ...row_02.acquisition import analyzers,histogram,projector
from ...row_09.native_energy_transfer.__main__ import references

HERE=Path(__file__).resolve().parent
EDGE=(0,1);SETTING=math.sqrt(2)
EXPOSURES=(0.,.25,.5,1.,1.5,2.,3.)
SHOTS=2**24;FAMILY=32768;SEEDS=(926101,926113)


def registered_generator():
    """H comes from the registered generator, not a logarithm of a whole tick."""
    gamma,delta=law.cell_seam_terms(EDGE)
    h=-law.THETA*(1j*SETTING*gamma+SETTING**2*delta)
    if np.max(abs(h-h.conj().T))>1e-13:raise ArithmeticError('native generator not Hermitian')
    return h


def native_partial(exposure):
    """The SPEC-registered partial exposure, with the usual public commitment."""
    return law.kraus(expm(-1j*float(exposure)*registered_generator()))


def fiducials(frame):
    rays=[frame[:,i] for i in range(3)]
    return rays+[(rays[i]+phase*rays[j])/math.sqrt(2)
                 for i,j in ((0,1),(0,2),(1,2)) for phase in (1.,1j)]


def phase_bank(rng,sector,exposure):
    frame=references()[0][sector][0];g,e=frame[:,:2].T
    density=law.channel(native_partial(exposure),projector((g+e)/math.sqrt(2)))
    data={axis:histogram(rng,[law.probability(density,p) for p in analyzers(g,e,axis)],SHOTS)
          for axis in ('X','Y')}
    phase=angle_read(data,FAMILY)
    return {'banks':data,'positive_phase_interval_99':[-phase[1],-phase[0]]}


def structural_audit():
    h=registered_generator();native=law.seam_kraus(EDGE,SETTING)
    whole=max(float(np.max(abs(a-b))) for a,b in zip(native_partial(1.),native,strict=True))
    identity=group=unitary=0.;span=[]
    for b in (0,1):
        m=references()[0][b][0];small=m.conj().T@h@m
        p=fiducials(np.eye(3,dtype=complex))
        span.append(int(np.linalg.matrix_rank(np.array([projector(v).ravel() for v in p]))))
        for s in EXPOSURES:
            u=m.conj().T@expm(-1j*s*h)@m
            unitary=max(unitary,float(np.max(abs(u.conj().T@u-np.eye(3)))))
            if s==0:identity=max(identity,float(np.max(abs(u-np.eye(3)))))
            for t in EXPOSURES:
                group=max(group,float(np.max(abs(expm(-1j*(s+t)*small)-expm(-1j*s*small)@expm(-1j*t*small)))))
    m=references()[0][0][0];g,e=m[:,:2].T
    alias=h+2*math.pi*projector(e)
    whole_alias=float(np.max(abs(expm(-1j*alias)-expm(-1j*h))))
    start=projector((g+e)/math.sqrt(2));effect=projector((g+e)/math.sqrt(2))
    def yes(generator,t):
        u=expm(-1j*t*generator)
        return law.probability(u@start@u.conj().T,effect)
    alias_gap=abs(yes(alias,.25)-yes(h,.25))
    warped=float(np.max(abs(expm(-1j*4*h)-expm(-1j*h)@expm(-1j*h))))
    if max(whole,identity,group,unitary,whole_alias)>2e-12 or span!=[9,9] or min(alias_gap,warped)<.1:
        raise ArithmeticError('native flow structure or sensitivity audit failed')
    return {'whole_tick_native_kraus_residual':f'{whole:.6e}',
            'M3_identity_residual':f'{identity:.6e}','M3_group_law_residual':f'{group:.6e}',
            'M3_unitarity_residual':f'{unitary:.6e}','fiducial_spans':span,
            'aliased_generator_whole_tick_residual':f'{whole_alias:.6e}',
            'aliased_generator_quarter_tick_probability_gap':alias_gap,
            'squared_exposure_group_defect':warped,
            'public_six_level_channel_is_full_M6_automorphism':False}


def run():
    refs,_=references();labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        clocks={str(b):{str(t):phase_bank(rng,b,t) for t in EXPOSURES} for b in (0,1)}
        source={str(b):{str(t):phase_bank(rng,b,t) for t in EXPOSURES} for b in (0,1)}
        tomography={};rates={}
        radius=signed_error(SHOTS,FAMILY)/2
        for b in (0,1):
            m,levels=refs[b];rays=fiducials(m);sector=law.SECTORS[b]
            for t in EXPOSURES:
                operations=native_partial(t)
                for i,v in enumerate(rays):
                    density=law.channel(operations,projector(v))
                    for j,w in enumerate(rays):
                        effect=projector(w)
                        probabilities=[law.probability(density,effect),law.probability(density,sector-effect),law.probability(density,law.SECTORS[1-b])]
                        bank=histogram(rng,probabilities,SHOTS)
                        if abs(bank['draws'][0]/SHOTS-probabilities[0])>radius:raise ArithmeticError('process bank missed simultaneous enclosure')
                        tomography[f'{b}/{t}/{i}/{j}']=bank
                if t:
                    numerator=source[str(b)][str(t)]['positive_phase_interval_99']
                    clock=clocks['1'][str(t)]['positive_phase_interval_99']
                    if min(numerator[0],clock[0])<=0:raise ArithmeticError('shared-event clock unresolved')
                    ratio=[numerator[0]/clock[1],numerator[1]/clock[0]]
                    expected=levels[1]/refs[1][1][1]
                    if not ratio[0]<=expected<=ratio[1]:raise ArithmeticError('common observer-time rate missed')
                    rates[f'{b}/{t}']={'gap_per_common_clock_radian_interval_99':ratio,'computed_gap_rate':expected}
        calibration=clocks['1']['1.0']['positive_phase_interval_99'];joined={}
        for t in EXPOSURES:
            phase=clocks['1'][str(t)]['positive_phase_interval_99']
            interval=[max(0.,phase[0])/calibration[1],max(0.,phase[1])/calibration[0]]
            if not interval[0]<=t<=interval[1]:raise ArithmeticError('affine shared-event calibration failed')
            joined[str(t)]={'exposure_read_from_clock_interval_99':interval}
        labs.append({'seed':seed,'independent_clock_cohorts':clocks,'source_ramsey_cohorts':source,
                     'complete_M3_process_banks':tomography,'common_clock_gap_rates':rates,'shared_event_clock_calibration':joined})
    paths=[HERE/'DESIGN.md',HERE/'PROOF.md',HERE/'__main__.py',HERE.parents[2]/'SPEC.md',Path(law.__file__),
           HERE.parents[1]/'clock_readout.py',HERE.parents[1]/'row_02/acquisition.py',
           HERE.parents[1]/'row_09/native_energy_transfer/__main__.py',HERE.parents[1]/'row_09/__main__.py']
    return {'schema':'oph.mv.native_observer_time.v1','shots_per_bank':SHOTS,'exposures':list(EXPOSURES),
            'source_edge':list(EDGE),'posted_contrast':SETTING,'common_clock_sector':1,
            'native_source_inputs':{'theta':law.THETA,'edge_vectors_by_triplet':[vectors[list(EDGE)].tolist() for vectors in law.port_vectors()]},
            'native_generator_definition':'H=-theta*(i*s*Gamma+s^2*Delta); partial K_b(t)=exp(-i*t*H)P_b',
            'structural_audit':structural_audit(),'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'labs':labs,'result':'Registered native fractional service and shared-event material hands attach the nontrivial full-M3 flow to the stated observer-time unit. Finite Stone fixes its generator gaps up to the center.',
            'scope':'Native exposure-family observer-time Hamiltonian; no full-M6 precommit access, universal proper-time or mass-shell assertion.'}


if __name__=='__main__':run_cli(__file__,run)
