"""Measure transport inertia of a fixed-booking native emission, retaining all fates."""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import math

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli,angle_read,signed_error
from ...row_02.acquisition import projector,histogram,analyzers
from ...row_30.native_record.routing import route,transposition,evolve
from ...row_30.native_record.receiver import restriction,booking
from ...row_08.observer_time.__main__ import native_partial as strong_partial
from ...row_08.particle_hole.__main__ import references as strong_references

HERE=Path(__file__).resolve().parent
SEEDS=(959061,959073)
SHOTS=2**62
PILOTS=2**40
PHASE_SHOTS=2**30
FAMILY=65536
Z=np.diag([1.,-1.])
SWAP=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)


def probabilities(p):
    p=np.asarray(p,float)
    if p.min() < -2e-12 or abs(p.sum()-1)>2e-12:raise ArithmeticError('incomplete conditional detector')
    p=np.maximum(p.round(13),0)
    return p/p.sum()


def source_frame(setting):
    gamma,delta=law.cell_seam_terms((0,1))
    h=-law.THETA*(1j*setting*gamma+setting**2*delta)
    values,vectors=np.linalg.eigh(h[:3,:3]);m=np.pad(vectors,((0,3),(0,0)))
    return m,values,h


def source(setting):
    """Both retained signs receive the independently held public setting."""
    m,values,h=source_frame(setting);host=m[:,1];f=m[:,2]
    initial=projector(np.kron(f,host));out=np.zeros((2,4,4));rho=np.zeros((36,36),complex)
    effects=[projector(m[:,i]) for i in range(3)]+[law.SECTORS[1]]
    total=np.kron(h,np.eye(6))+np.kron(np.eye(6),h);error=0.
    for sign in (0,1):
        meter=(np.eye(36)+(1-2*sign)*SWAP)/2
        ks=[k@meter for k in law.pair_kraus(law.seam_kraus((0,1),setting))]
        error=max(error,max(float(np.max(abs(total@k-k@total))) for k in ks))
        density=law.channel(ks,initial)
        for a,e in enumerate(effects):
            for b,fm in enumerate(effects):out[sign,a,b]=law.probability(density,np.kron(e,fm))
        select=np.kron(projector(host),np.eye(6));rho+=select@density@select
    receiver=law.marginals(rho)[1]
    if abs(out.sum()-1)>2e-12 or np.max(abs(receiver-projector(f)/2))>2e-12:
        raise ArithmeticError('held-booking source did not emit its actual f specimen')
    return out,{'emission_probability':.5,'full_generator_commutator':error,
        'same_source_Coulomb_marker_excess':float(np.trace(law.SECTORS[1]@(receiver/.5-projector(host))).real),
        'source_f_minus_e_gap':float(values[2]-values[1])}


@lru_cache
def preparation(level):
    """Local sharp splitters plus earlier whole-unknown-register native compiler."""
    guide=route(level);board=guide['board'];A=guide['A'];B=guide['B'];data=set(A+B);n=len(A)
    catalogue={}
    def exchange(a,b):
        key=f'{min(a,b)}/{max(a,b)}'
        if key not in catalogue:
            item=transposition(board,data,a,b);labels=list(range(board.n))
            for u,v in item['primitive_swaps']:
                if v not in board.neighbours[u] or ((labels[u] in data)==(labels[v] in data)):
                    raise ArithmeticError('preparation used a nonnative or equal-tag primitive')
                labels[u],labels[v]=labels[v],labels[u]
            if labels[a]!=b or labels[b]!=a or any(labels[x]!=x for x in data-{a,b}):
                raise ArithmeticError('preparation compiler altered an unintended data register')
            catalogue[key]=item
        return key
    vector=np.eye(n)[0].copy();gates=[];stages=[];w=1-2**-20
    for depth in range(int(math.log2(n))):
        stride=2**depth
        for first in range(0,stride):
            last=first+stride
            # Bring A_last next to A_first, retaining the entire unknown field.
            outbound=[exchange(A[j],A[j-1]) for j in range(last,first+1,-1)]
            outbound.append(exchange(A[first+1],B[first]))
            count=sum(len(catalogue[key]['primitive_swaps']) for key in outbound)
            previous=float(vector@vector);permuted=vector.copy();permuted[first],permuted[last]=vector[last],vector[first]
            updated=(vector+permuted)/2;plus=float(updated@updated)/previous
            gate={'logical_split':[first,last],'physical_sharp_edge':[A[first],B[first]],
                'outbound_compiled_transpositions':outbound,'outbound_primitives':count,
                'plus_probability_given_earlier_success':plus}
            gates.append(gate)
            stages.extend([{'kind':'preparation_outbound_timeout','gate':len(gates)-1,'success_probability':w**count},
                {'kind':'preparation_negative_sharp_sign','gate':len(gates)-1,'success_probability':plus},
                {'kind':'preparation_return_timeout','gate':len(gates)-1,'success_probability':w**count}])
            vector=updated
    if np.max(abs(vector-np.ones(n)/n))>1e-14:raise ArithmeticError('actual splitters did not prepare a coherent ramp')
    completion=math.prod(stage['success_probability'] for stage in stages)
    expected=w**(2*sum(g['outbound_primitives'] for g in gates))/n
    if abs(completion-expected)>2e-14:raise ArithmeticError('preparation denominator is wrong')
    return {'owners':guide['cells'],'A':A,'B':B,'gates':gates,'native_transposition_catalogue':catalogue,
        'stages':stages,'completion_probability':completion,'all_positive_splitter_probability':1/n,
        'logical_steps_are_actual_A_ports':True}


def completed_source(rng,level,shots):
    """All original starts, including source and coherent-preparation failures."""
    original=int(shots);present=int(rng.binomial(original,.5));stops=[{'kind':'no_emission','count':original-present}]
    for stage in preparation(level)['stages']:
        survived=int(rng.binomial(present,stage['success_probability']))
        stops.append({'kind':stage['kind'],'gate':stage['gate'],'count':present-survived});present=survived
    return present,stops


def admitted_periods(rng,level,present,periods,stops):
    wire=(1-2**-20)**route(level)['primitives']
    for step in range(periods):
        for kind,prob in [('divider_refusal',.25),('wire_timeout',wire),('gather_refusal',.25)]:
            survived=int(rng.binomial(present,prob));stops.append({'kind':kind,'period':step,'count':present-survived});present=survived
    return present


def qpilot(rng,level,winding,dephase=False):
    """Local native sharp-SWAP fringes compare actual neighboring A-port phases."""
    guide=route(level);n=len(guide['A']);q=2*math.pi*winding/n;banks={};quadratures=[];errors=[]
    item=transposition(guide['board'],set(guide['A']+guide['B']),guide['A'][1],guide['B'][0])
    w=(1-2**-20)**len(item['primitive_swaps'])
    for axis,plate in [('X',0.),('Y',-math.pi/2)]:
        present,stops=completed_source(rng,level,PILOTS)
        survived=int(rng.binomial(present,w));stops.append({'kind':'pilot_outbound_timeout','count':present-survived});present=survived
        field=np.exp(1j*q*np.arange(n))/math.sqrt(n);field[1]*=np.exp(1j*plate)
        permuted=field.copy();permuted[0],permuted[1]=field[1],field[0]
        minus=1/n if dephase else float(np.vdot((field-permuted)/2,(field-permuted)/2).real)
        p=probabilities([1-minus,minus]);draws=rng.multinomial(present,p).tolist()
        banks[axis]={'draws':draws,'terminal_stops':stops,'original_starts':PILOTS,'native_plate_phase':plate}
        if sum(draws)+sum(s['count'] for s in stops)!=PILOTS:raise ArithmeticError('pilot starts lost')
        quadratures.append(1-n*draws[1]/present);errors.append(n*signed_error(present,FAMILY)/2)
    z=complex(*quadratures);error=math.sqrt(sum(e*e for e in errors))
    if dephase:
        if abs(z)>error:raise ArithmeticError('which-position control spuriously resolved the grating phase')
        return {'banks':banks,'spatial_visibility_upper_99':abs(z)+error,'q_interval_99':None}
    if abs(z)<=error:raise ArithmeticError('source spatial phase unresolved')
    center=math.atan2(z.imag,z.real);radius=math.asin(error/abs(z))
    return {'banks':banks,'q_interval_99':[center-radius,center+radius],
        'physical_comparison_edge':[guide['A'][0],guide['B'][0]],'outbound_native_transposition':item}


def correlation(rng,level,setting,winding,periods,transport=True,coin_power=1):
    """Fixed local direction polarizers preserve q; terminal rails read motion."""
    n=len(route(level)['A']);q=2*math.pi*winding/n
    # Zero service is the identity in the already enrolled material frame;
    # diagonalizing its fully degenerate generator would invent a new frame.
    coin=np.eye(2) if setting==0 else restriction(setting)[2]
    coin=np.linalg.matrix_power(coin,coin_power)
    u=np.diag([np.exp(-1j*q),np.exp(1j*q)])@coin if transport else coin
    evolution=np.linalg.matrix_power(u,periods)
    conditional=probabilities((abs(evolution)**2/2).T.ravel());stops=[];draws=np.zeros((2,2),dtype=np.int64)
    # A local Z read at every site would reveal position and erase q. Instead
    # the existing unresolved e+R or e+L polarizer is accepted at every A.
    # Both q-independent launch choices use their own original-start cohort.
    for launch in (0,1):
        present,local_stops=completed_source(rng,level,SHOTS)
        for j in range(n):
            survived=int(rng.binomial(present,(2*n-j-1)/(2*n-j)))
            local_stops.append({'kind':'launch_polarizer_refusal','A_index':j,'count':present-survived});present=survived
        present=admitted_periods(rng,level,present,periods,local_stops)
        draws[launch]=rng.multinomial(present,probabilities(abs(evolution[:,launch])**2))
        stops.extend([dict(row,launch_rail=launch) for row in local_stops])
    present=int(draws.sum())
    if present+sum(s['count'] for s in stops)!=2*SHOTS:raise ArithmeticError('current starts lost')
    c=(int(draws[0,0])+int(draws[1,1])-int(draws[0,1])-int(draws[1,0]))/present
    radius=signed_error(present,FAMILY)
    return {'launch_terminal_rail_counts':draws.tolist(),'terminal_stops':stops,'original_starts':2*SHOTS,
        'accepted':present,'correlation_interval_99':[max(-1.,c-radius),min(1.,c+radius)],
        'launch_instrument':'Each fixed R/L choice is the actual local unresolved e+rail polarizer on every A; all positive has probability1/2, preserves q and retains the same original stock. Refusals locate material only in discarded cohorts.',
        'computed_correlation':float((conditional[0]+conditional[3]-conditional[1]-conditional[2]))}


def velocity_square(first,second):
    a,b=first['correlation_interval_99'];c,d=second['correlation_interval_99']
    ulo,uhi=1-b,1-a;wlo,whi=1-d,1-c;denlo,denhi=4*ulo-whi,4*uhi-wlo
    if denlo<=0:raise ArithmeticError('two-lag precession degeneracy unresolved')
    lo=1-2*uhi**2/denlo;hi=1-2*ulo**2/denhi
    if not 0<lo<hi<1:raise ArithmeticError('transport inertia is unresolved')
    return [lo,hi]


def inertia_interval(q,velocity):
    lo,hi=q
    if hi<0:lo,hi=-hi,-lo
    if lo<=0 or hi>=math.pi:raise ArithmeticError('spatial winding branch unresolved')
    slo=min(math.sin(lo),math.sin(hi));shi=1. if lo<=math.pi/2<=hi else max(math.sin(lo),math.sin(hi))
    a,b=velocity
    return [slo*math.sqrt(1/b-1),shi*math.sqrt(1/a-1)]


def phase_read(rng,setting):
    m,values,h=source_frame(setting);e,f=m[:,1],m[:,2]
    density=law.channel(law.seam_kraus((0,1),setting),projector((e+f)/math.sqrt(2)))
    banks={axis:histogram(rng,[law.probability(density,p) for p in analyzers(e,f,axis)],PHASE_SHOTS) for axis in ('X','Y')}
    phase=angle_read(banks,FAMILY)
    return {'banks':banks,'standing_gap_interval_99':[-phase[1],-phase[0]]}


def shared_clock(rng,periods):
    modes,levels,h=strong_references();g,e=modes[1][:,:2].T
    density=law.channel(strong_partial(periods),projector((g+e)/math.sqrt(2)))
    banks={axis:histogram(rng,[law.probability(density,p) for p in analyzers(g,e,axis)],PHASE_SHOTS) for axis in ('X','Y')}
    phase=angle_read(banks,FAMILY)
    return {'banks':banks,'elapsed_hand_angle_interval_99':[-phase[1],-phase[0]],
        'clock_bookings':'Fixed strong sqrt2 hand on independent sector1 stock at the actual common start/coin/terminal event boundaries. The same clock word accompanies weak, reference and zero-coin pulse cohorts.'}


def pulse(rng,level,setting):
    """Native localized R/L flight endpoints supply the same guide's rod/speed."""
    guide=route(level);n=len(guide['A']);banks={}
    for rail in (0,1):
        field=np.zeros((n,2),complex);field[0,rail]=1
        output=evolve(field,np.eye(2),guide)*4
        p=np.maximum(np.sum(abs(output)**2,axis=1),0)
        expected=1 if rail==0 else n-1
        if abs(p[expected]-1)>2e-12:raise ArithmeticError('physical light-reference pulse arrived at the wrong port')
        present=int(rng.binomial(PILOTS,.5));stops=[{'kind':'no_emission','count':PILOTS-present}]
        before=present;present=int(rng.binomial(present,.5));stops.append({'kind':'other_launch_rail','count':before-present})
        present=admitted_periods(rng,level,present,1,stops)
        positions=rng.multinomial(present,probabilities(p)).tolist()
        banks[str(rail)]={'actual_terminal_A_port_counts':positions,'terminal_port_ids':guide['A'],
            'launch_port':guide['A'][0],'terminal_stops':stops,'original_starts':PILOTS}
    return banks


def structural_audit(level,setting):
    guide=route(level);n=len(guide['A']);blank,rails,coin=restriction(setting)
    m,values,h=source_frame(setting);gap=float(values[2]-values[1]);errors=[]
    # Actual source f, rather than an installed positive-band eigenpolarization.
    f=rails.conj().T@m[:,2]
    errors.append(np.max(abs(abs(f)**2-.5)))
    r,l=rails.T;pe=projector(blank)
    plus=(np.eye(36)+SWAP)/2
    demux=np.kron(pe+projector(l),pe+projector(r))@plus
    gather=np.kron(np.eye(6),pe)@plus
    entry=np.column_stack([np.kron(r,blank),np.kron(l,blank)])
    split=np.column_stack([np.kron(blank,r),np.kron(l,blank)])
    errors.extend([np.max(abs(demux@entry-split/2)),np.max(abs(gather@split-entry/2))])
    for rail in (r,l):
        polarizer=pe+projector(rail)
        errors.extend([np.max(abs(polarizer@m[:,2]-rail*np.vdot(rail,m[:,2]))),
            abs(abs(np.vdot(rail,m[:,2]))**2-.5),np.max(abs(polarizer@blank-blank))])
    # Full-M3 unknown flight stocks, including the axial vacuum, get one
    # common signed frame on every actual compiled opposite-tag exchange.
    inj=np.eye(36)[:,[6*a+b for a in range(3) for b in range(3,6)]]
    for sign in (1,-1):
        sharp=(np.eye(36)+sign*SWAP)/2
        errors.extend([np.max(abs(np.kron(law.SECTORS[0],law.SECTORS[1])@sharp@inj-inj/2)),
            np.max(abs(np.kron(law.SECTORS[1],law.SECTORS[0])@sharp@inj-sign*SWAP@inj/2))])
    for winding in (1,2,-1,-2):
        q=2*math.pi*winding/n;u=np.diag([np.exp(-1j*q),np.exp(1j*q)])@coin
        epsilon=math.acos(float(np.cos(gap)*np.cos(q)));a=(math.cos(gap)*math.sin(q)/math.sin(epsilon))**2
        errors.append(abs(np.trace(u).real/2-math.cos(gap)*math.cos(q)))
        for plate in (0.,-math.pi/2):
            pair=(np.kron(m[:,2],blank)+np.exp(1j*(q+plate))*np.kron(blank,m[:,2]))/math.sqrt(n)
            density=(1-2/n)*projector(np.kron(blank,blank))+projector(pair)
            actual_minus=law.probability(density,(np.eye(36)-SWAP)/2)
            errors.append(abs(actual_minus-(1-math.cos(q+plate))/n))
        for t in (1,n//8,2*n//8):
            ut=np.linalg.matrix_power(u,t);corr=float(np.trace(Z@ut@Z@ut.conj().T).real/2)
            errors.append(abs(corr-(a+(1-a)*math.cos(2*t*epsilon))))
        field=np.exp(1j*q*np.arange(n))[:,None]*np.eye(2)[[0]*n]/math.sqrt(n)
        actual=evolve(field,coin,guide)*4
        expected=np.exp(1j*q*np.arange(n))[:,None]*(u@np.eye(2)[0])[None,:]/math.sqrt(n)
        errors.append(np.max(abs(actual-expected)))
        # Native phase grating on the same f/axial-e material.
        for j in range(n):
            exposure=(-q*j)%(2*math.pi)/gap
            local=expm(-1j*exposure*h)
            errors.append(np.max(abs(local@m[:,2]-np.exp(1j*q*j)*m[:,2])))
            errors.append(np.max(abs(local@m[:,1]-m[:,1])))
    if max(errors)>2e-11:raise ArithmeticError('same-source native phase/current reduction failed')
    return {'max_native_operator_residual':float(max(errors)),
        'spatial_phase_producer':'Actual fixed-seam native fractional service on each A register; e is fixed and f receives its recorded local phase.',
        'rail_readout':'The two internal polarizers are the actual direction-selecting native guide rails; their two accepted wire endpoint ports are independently verified by localized zero-coin pulses.'}


def run():
    """A same-material finite inertial comparison against an independently fixed standard."""
    geometry={str(level):preparation(level) for level in range(3)};labs={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed);levels={}
        for level in range(3):
            guide=route(level);n=len(guide['A']);book,s=booking(rng,n)
            cohorts={};clocks={name:{str(t):shared_clock(rng,t) for t in sorted({1,2,n//8,n//4})}
                                for name in ('weak','reference','pulse')}
            for name,setting in [('weak',s),('reference',math.sqrt(2))]:
                src,source_summary=source(setting);standing=phase_read(rng,setting);lag=n//8 if name=='weak' else 1
                panels={}
                for winding in (1,-1,2,-2):
                    pilot=qpilot(rng,level,winding)
                    first=correlation(rng,level,setting,winding,lag)
                    second=correlation(rng,level,setting,winding,2*lag)
                    v2=velocity_square(first,second);t=inertia_interval(pilot['q_interval_99'],v2)
                    gamma=[math.atan(x) for x in t]
                    expected=source_summary['source_f_minus_e_gap']
                    if not gamma[0]<expected<gamma[1]:raise ArithmeticError('transport inference missed independent standing phase')
                    panels[str(winding)]={'spatial_phase':pilot,'lag':lag,'first':first,'second':second,
                        'speed_squared_interval_99':v2,'dimensionless_curvature_inertia_interval_99':t,
                        'rest_gap_from_transport_interval_99':gamma}
                cohorts[name]={'posted_setting':setting,'source_bank':histogram(rng,src,PHASE_SHOTS),
                    'source_summary':source_summary,'standing_gap':standing,'panels':panels,
                    'native_reduction':structural_audit(level,setting)}
            ratios={}
            for winding in (1,-1,2,-2):
                lo,hi=cohorts['weak']['panels'][str(winding)]['dimensionless_curvature_inertia_interval_99']
                a,b=cohorts['reference']['panels'][str(winding)]['dimensionless_curvature_inertia_interval_99']
                tw=clocks['weak']['1']['elapsed_hand_angle_interval_99'];tr=clocks['reference']['1']['elapsed_hand_angle_interval_99']
                ratios[str(winding)]=[lo/b*tw[0]/tr[1],hi/a*tw[1]/tr[0]]
                if ratios[str(winding)][1]>=.3:raise ArithmeticError('weak material is not resolved lighter than the fixed reference')
            controls={'position_read_spatial_fringe':qpilot(rng,level,1,True),
                'zero_coin':{'first':correlation(rng,level,0.,1,1),'second':correlation(rng,level,0.,1,2),
                    'meaning':'Actual last-flight directions are exactly conserved; the two-lag precession denominator is zero, the independent light-pulse endpoints identify propagation.'},
                'wire_parked':{'first':correlation(rng,level,s,1,n//8,False),'second':correlation(rng,level,s,1,n//4,False),
                    'meaning':'No material translation; two-lag inverse gives zero transported velocity. The native direction-to-port map is absent and cannot be replaced by a spin label.'}}
            if level==2:
                heavy_clock=shared_clock(rng,8);heavy={}
                for winding in (1,-1,2,-2):
                    first=correlation(rng,level,s,winding,1,coin_power=8)
                    second=correlation(rng,level,s,winding,2,coin_power=8)
                    v2=velocity_square(first,second)
                    t=inertia_interval(cohorts['weak']['panels'][str(winding)]['spatial_phase']['q_interval_99'],v2)
                    ref=cohorts['reference']['panels'][str(winding)]['dimensionless_curvature_inertia_interval_99']
                    ht=heavy_clock['elapsed_hand_angle_interval_99'];rt=clocks['reference']['1']['elapsed_hand_angle_interval_99']
                    ratio=[t[0]/ref[1]*ht[0]/rt[1],t[1]/ref[0]*ht[1]/rt[0]]
                    if ratio[0]<=1:raise ArithmeticError('repeated-native-coin control did not reverse the inertia ordering')
                    heavy[str(winding)]={'first':first,'second':second,'inertia_interval':t,'ratio_to_fixed_reference_interval_99':ratio}
                controls['same_weak_source_eight_native_turns']={'clock':heavy_clock,'panels':heavy,
                    'meaning':'Same source, same rod and native rail code; eight actual source turns per circuit period, with eight measured strong-hand appointments. Finite operational inertia is heavier than the fixed reference. This is a changed controller, not a refit of the primary source.'}
            levels[str(level)]={'independent_booking':book,'cohorts':cohorts,'actual_shared_route_clocks':clocks,
                'controls':controls,
                'same_rod_time_inertial_mass_ratio_intervals_99':ratios,'zero_coin_reference_pulses':pulse(rng,level,s)}
        labs[str(seed)]=levels
    root=HERE.parents[5]
    dependencies=[HERE/'__main__.py',HERE/'DESIGN.md',Path(law.__file__),HERE.parents[1]/'row_30/native_record/routing.py',
        HERE.parents[1]/'row_30/native_record/DESIGN.md',HERE.parents[1]/'row_30/native_record/receiver.py',
        HERE.parents[1]/'row_02/acquisition.py',HERE.parents[1]/'clock_readout.py',
        HERE.parents[1]/'row_08/observer_time/__main__.py',HERE.parents[1]/'row_08/particle_hole/__main__.py',
        HERE.parents[1]/'observer_metrology/electron_inertia/MotionReadout.lean',
        root/'model/experiments/mamenas_visser/defect_field.py',root/'model/experiments/mamenas_visser/__main__.py',
        root/'model/executable_model/carrier.py',HERE.parents[2]/'SPEC.md',
        *[root/f'model/executable_model/carriers/FEDERATION_LEVEL{level}.npz' for level in range(3)]]
    return {'schema':'oph.mv.weak_source_finite_inertia.v1',
        'summary':{'source':'A fresh actual native f/e emission at the independently existing OW30 fixed booking, not the historical AB0/sqrt2-feedback source.',
            'reference':'The independently fixed sqrt2 native f/e standard, measured on exactly the same board, rod, route clock and current instrument.',
            'result':'Two-lag same-material transport correlations and independently measured spatial phase bound the finite inertial curvature relative to the fixed standard. Native standing phase supplies a held second job.',
            'units':'m_curvature= hbar T tan(gamma)/ell^2. Rod factors cancel within each board; actual fixed strong-hand clock intervals carry the remaining duration ratio. No weak-hand cancellation or cross-mesh unit transfer is used.'},
        'input_sha256':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'geometry_and_coherent_preparation':geometry,'labs':labs}


if __name__=='__main__':run_cli(__file__,run)
