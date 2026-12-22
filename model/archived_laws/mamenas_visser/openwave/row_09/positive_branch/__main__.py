"""Measure which actual emitted source lies on the positive guide-envelope branch."""
from hashlib import sha256
from pathlib import Path
import json,math
import numpy as np

from ...clock_readout import run_cli,signed_error
from ...row_02.acquisition import histogram,projector
from ...row_30.native_record.routing import route,evolve
from ...row_30.native_record.receiver import restriction
from ..native_energy_transfer.__main__ import law,branches,references
from ..emission_flight.__main__ import flight_coin
from ..coulomb_source.__main__ import assay
from ..envelope_echo.__main__ import frame_effects
from ...clock_readout import angle_read

HERE=Path(__file__).resolve().parent
SHOTS=2**42;SOURCE_SHOTS=2**26;LIMIT=8192;SEEDS=(925401,925409)


def actual_source(level,host_level=0):
    (m,_),_=references()[0];g=m[:,host_level];excited=m[:,level]
    input=projector(np.kron(excited,g));effects=[projector(m[:,i]) for i in range(3)]+[law.SECTORS[1]]
    source=np.zeros((2,4,4));retained=branches();material=np.zeros((2,2),complex)
    path_basis=np.column_stack((np.kron(g,excited),np.kron(excited,g)))
    event=projector(path_basis[:,0]);paths=[];conditional=np.zeros((6,6),complex)
    for a,ops in enumerate(retained):
        first=law.channel(ops,input)
        for i,ei in enumerate(effects):
            for j,ej in enumerate(effects):source[a,i,j]=law.probability(first,np.kron(ei,ej))
        received=event@first@event
        conditional+=np.trace(received.reshape(6,6,6,6),axis1=0,axis2=2)
        for sign,second in zip((1,-1),retained,strict=True):
            output=law.channel(second,received);local=path_basis.conj().T@output@path_basis
            correction=np.diag([1.,sign]);material+=correction@local@correction
            paths.append({'emitter_AB':1-2*a,'splitter_AB':sign,'probability_per_start':float(np.trace(output).real)})
    p=float(np.trace(conditional).real)
    if abs(p-.5)>1e-12 or np.max(abs(material-.25*np.ones((2,2))))>1e-12:raise ArithmeticError('actual source/splitter closure failed')
    conditional/=p
    host=projector(g)
    charge=max(float(np.max(abs(assay(conditional,t).sum(0)-assay(host,t).sum(0)))) for t in (0,1))
    if charge>2e-12:raise ArithmeticError('same emitted source changes the finite marker response')
    return source,material,paths,charge


def field_banks(level,guide,setting,material,rng,host_level=0):
    n=len(guide['cells'])
    if host_level==0:
        coin,_,_=flight_coin(setting);vector=np.array([1.,1. if level==1 else -1.])/math.sqrt(2)
    else:
        blank,rails,_=restriction(math.sqrt(2));U=sum(law.seam_kraus((0,1),setting))
        coin=(rails.conj().T@U@rails)/np.vdot(blank,U@blank)
        vector=rails.conj().T@references()[0][0][0][:,level]
    field=np.zeros((n,2),complex);field[0]=vector
    wire=math.exp(guide['primitives']*math.log1p(-2**-20));data={}
    moving,parked0=np.diag(material).real
    for stop in (0,1,2):
        test=np.ones(n)/math.sqrt(n);amplitude=np.vdot(test,field@vector.conj())
        projected=wire**stop*(parked0+moving*abs(amplitude)**2);signal=wire**stop*material[0,1]*amplitude
        other=wire**stop*moving*(np.vdot(field,field).real-abs(amplitude)**2)
        refused=timeout=0.;remaining=moving;parked=parked0
        for _ in range(stop):
            refused+=.75*remaining;timeout+=(1-wire)*(parked+.25*remaining)
            refused+=wire*.25*.75*remaining;remaining*=wire/16;parked*=wire
        for axis,contrast in (('X',2*signal.real),('Y',2*signal.imag)):
            probabilities=[(projected+contrast)/2,(projected-contrast)/2,other,refused,timeout,.5]
            data[f'{stop}/{axis}']=histogram(rng,probabilities,SHOTS)
        if stop<2:field=evolve(field,coin,guide)
    return data


def signed(bank):return (bank['draws'][0]-bank['draws'][1])/SHOTS


def decode(active,idle,mu):
    radius=signed_error(SHOTS,LIMIT);gain=signed(idle['1/X']);gainlow=gain-radius
    if gainlow<=0:raise ArithmeticError('source-matched gain unresolved')
    z=complex(signed(active['1/X']),signed(active['1/Y']))/gain
    error=math.sqrt(2)*radius/gainlow+abs(z)*radius/gainlow
    phase=math.atan2(z.imag,z.real);phaseerror=math.asin(error/abs(z))
    raw=[-phase-phaseerror,-phase+phaseerror];centered=[raw[0]-mu[1],raw[1]-mu[0]]
    z2=complex(signed(active['2/X']),signed(active['2/Y']))/signed(idle['2/X'])
    error2=math.sqrt(2)*radius/(signed(idle['2/X'])-radius)+abs(z2)*radius/(signed(idle['2/X'])-radius)
    residual=abs(z2-z*z);allow=error2+2*abs(z)*error+error**2
    if residual>allow:raise ArithmeticError('second source-resolved phase step failed')
    return {'one_period_raw_frequency_interval_99':raw,'centered_frequency_interval_99':centered,
            'second_time_complex_residual':residual,'second_time_allowance_99':allow}


def axial_trace_calibration(rng):
    (m,_),_=references()[0];low,blank,high=m.T
    G=np.kron(blank,blank);A=(np.kron(low,high)-np.kron(high,low))/math.sqrt(2)
    density=law.channel(law.pair_kraus(law.seam_kraus((0,1),math.sqrt(2))),projector((G+A)/math.sqrt(2)))
    banks={axis:histogram(rng,[law.probability(density,p) for p in frame_effects(G,A,axis)],SOURCE_SHOTS) for axis in ('X','Y')}
    phase=angle_read(banks,LIMIT)
    return {'banks':banks,'mu_interval_99':[-phase[1]/2,-phase[0]/2]}


def run():
    prior=HERE.parent/'envelope_echo/results.json';clock=json.loads(prior.read_bytes());labs=[]
    for seed,cal_lab in zip(SEEDS,clock['labs'],strict=True):
        rng=np.random.default_rng(seed);sources={};panels={}
        ground_mu=cal_lab['local_calibrations'][str(math.sqrt(2))]['mu_interval_99']
        axial= axial_trace_calibration(rng)
        for sourcelevel,hostlevel,name in ((1,0,'e_over_g'),(2,0,'f_over_g'),(2,1,'f_over_e')):
            law_source,material,paths,charge=actual_source(sourcelevel,hostlevel)
            sources[name]={'donor_level':sourcelevel,'host_level':hostlevel,
                           'source_sign_level_bank':histogram(rng,law_source,SOURCE_SHOTS),
                           'source_splitter_paths':paths,'Coulomb_marker_host_residual':f'{charge:.6e}'}
            mu=ground_mu if hostlevel==0 else axial['mu_interval_99']
            for boardlevel in range(3):
                guide=route(boardlevel)
                idle=field_banks(sourcelevel,guide,0.,material,rng,hostlevel)
                active=field_banks(sourcelevel,guide,math.sqrt(2),material,rng,hostlevel)
                result=decode(active,idle,mu);interval=result['centered_frequency_interval_99']
                if (sourcelevel==1 and interval[1]>=0) or (sourcelevel==2 and interval[0]<=0):
                    raise ArithmeticError('actual source phase branch not resolved')
                panels[f'{name}/{guide["board"].cells}']={'idle':idle,'active':active,'reading':result}
        labs.append({'seed':seed,'independent_ground_blank_mu_interval_99':ground_mu,
                     'axial_blank_trace_calibration':axial,'sources':sources,'panels':panels})
    (m,levels),_=references()[0];h=m@np.diag(levels)@m.conj().T
    total=np.kron(h,np.eye(6))+np.kron(np.eye(6),h)
    commutator=max(float(np.max(abs(total@k-k@total))) for ops in branches() for k in ops)
    if commutator>2e-12:raise ArithmeticError('full source clock-generator conservation failed')
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',prior,HERE.parent/'native_energy_transfer/__main__.py',HERE.parent/'emission_flight/__main__.py']
    return {'schema':'oph.mv.actual_source_signed_branch.v2','shots_per_guide_bank':SHOTS,'shots_per_source_bank':SOURCE_SHOTS,
            'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'source_levels':['g','e','f','other sector'],'source_AB_signs':['plus','minus'],
            'source_clock_generator_commutator_residual':f'{commutator:.6e}',
            'posted_source_and_guide_active_setting':math.sqrt(2),
            'guide_family_scope':'Original axial-blank/conjugate-code structure at source-matched sqrt(2), not the historical weak setting2/N.',
            'guide_outcomes':['plus','minus','accepted orthogonal','divider refusal','wire timeout','no emission'],'labs':labs,
            'result':'The actual f donor against axial e emits the positive native-clock branch into the original axial-blank guide; no shifted blank or absolute-value branch selection is used.',
            'scope':'Source-matched signed translation character, conserved clock-generator excess and finite Coulomb-source response; conversion to proper-time physical energy retains its stated source-clock premise.'}


if __name__=='__main__':run_cli(__file__,run)
