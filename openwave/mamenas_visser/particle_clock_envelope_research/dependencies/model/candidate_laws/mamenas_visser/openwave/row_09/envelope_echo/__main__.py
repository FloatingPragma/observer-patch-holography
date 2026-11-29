"""Read the centered envelope after source-matched phase and attenuation calibration."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read,run_cli,signed_error
from ...row_02.acquisition import histogram,projector
from ...row_30.native_record.routing import route,evolve
from ..native_energy_transfer.__main__ import references,EDGE
from ..emission_flight.__main__ import flight_coin
from ..emission_flight.source import source_and_split

HERE=Path(__file__).resolve().parent
SHOTS=2**42; CAL=2**34; LIMIT=8192; SEEDS=(925071,925079)
STOPS=(0,1,2);WINDINGS=(0,1,-1,2)


def frame_effects(a,b,axis):
    phase=1. if axis=='X' else 1j
    plus=projector((a+phase*b)/math.sqrt(2));minus=projector((a-phase*b)/math.sqrt(2))
    return plus,minus,np.eye(len(a))-plus-minus


def local_calibration(setting,rng):
    (rays,_),_=references()[0];g,e,f=rays.T
    G=np.kron(g,g);A=(np.kron(e,f)-np.kron(f,e))/math.sqrt(2)
    pair=law.channel(law.pair_kraus(law.seam_kraus(EDGE,setting)),projector((G+A)/math.sqrt(2)))
    single=law.channel(law.seam_kraus(EDGE,setting),projector((e+f)/math.sqrt(2)))
    det_banks={axis:histogram(rng,[law.probability(pair,p) for p in frame_effects(G,A,axis)],CAL) for axis in ('X','Y')}
    split_banks={axis:histogram(rng,[law.probability(single,p) for p in frame_effects(e,f,axis)],CAL) for axis in ('X','Y')}
    det_phase=angle_read(det_banks,LIMIT);split_phase=angle_read(split_banks,LIMIT)
    mu=[-det_phase[1]/2,-det_phase[0]/2]
    a=[-split_phase[1]/2,-split_phase[0]/2]
    if max(abs(x) for x in mu)>=math.pi/2:raise ArithmeticError('trace phase half-angle branch unresolved')
    return {'determinant_XY':det_banks,'split_XY':split_banks,'mu_interval_99':mu,'rest_half_split_interval_99':a}


def symbol(guide,setting,winding):
    n=len(guide['cells']);test=np.exp(2j*math.pi*winding*np.arange(n)/n)/math.sqrt(n)
    coin,_,_=flight_coin(setting);matrix=np.zeros((2,2),complex)
    for i in (0,1):
        field=np.zeros((n,2),complex);field[:,i]=test
        returned=evolve(field,coin,guide)
        matrix[:,i]=[np.vdot(test,returned[:,j]) for j in (0,1)]
    return matrix


def law_bank(material,field,wire,stop,winding,direction,axis):
    n=len(field);test=np.exp(2j*math.pi*winding*np.arange(n)/n)/math.sqrt(n)
    amplitude=np.vdot(test,field[:,direction]);moving,parked=np.diag(material).real
    projected=wire**stop*(parked+moving*abs(amplitude)**2)
    signal=wire**stop*material[0,1]*amplitude
    signed=2*(signal.real if axis=='X' else signal.imag)
    other=wire**stop*moving*(np.vdot(field,field).real-abs(amplitude)**2)
    refused=timeout=0.
    for _ in range(stop):
        refused+=.75*moving;timeout+=(1-wire)*(parked+.25*moving)
        refused+=wire*.25*.75*moving;moving*=wire/16;parked*=wire
    p=[(projected+signed)/2,(projected-signed)/2,other,refused,timeout,1-np.trace(material).real]
    if min(p)<-1e-12 or abs(sum(p)-1)>1e-12:raise ArithmeticError('incomplete same-source guide instrument')
    return p


def acquire(guide,setting,preparation,read_path,rng):
    emission,material,source_signs=source_and_split(preparation,read_path)
    coin,_,_=flight_coin(setting);n=len(guide['cells']);wire=math.exp(guide['primitives']*math.log1p(-2**-20))
    banks={}
    for direction in (0,1):
        field=np.zeros((n,2),complex);field[0,direction]=1
        for stop in STOPS:
            for w in WINDINGS:
                for axis in ('X','Y'):
                    p=law_bank(material,field,wire,stop,w,direction,axis)
                    banks[f'{direction}/{stop}/{w}/{axis}']=histogram(rng,p,SHOTS)
            if stop<STOPS[-1]:field=evolve(field,coin,guide)
    return {'emission_probability':emission,'source_signs':source_signs,'banks':banks,'wire_probability':wire}


def mean(bank):return (bank['draws'][0]-bank['draws'][1])/SHOTS


def phase_decode(bank):
    admitted=[sum(bank[a]['draws'][:2]) for a in ('X','Y')]
    if min(admitted)==0:return None
    xy=[(bank[a]['draws'][0]-bank[a]['draws'][1])/n for a,n in zip(('X','Y'),admitted,strict=True)]
    z=complex(*xy);r=math.hypot(*(signed_error(n,LIMIT) for n in admitted))
    if abs(z)<=r:return None
    p=math.atan2(z.imag,z.real);d=math.asin(r/abs(z));return [p-d,p+d]


def compare(active,idle,calibration,n):
    radius=signed_error(SHOTS,LIMIT);mu=sum(calibration['mu_interval_99'])/2
    mur=(calibration['mu_interval_99'][1]-calibration['mu_interval_99'][0])/2
    rest=calibration['rest_half_split_interval_99'];rows={}
    for w in WINDINGS:
        q=2*math.pi*w/n
        reads={}
        for t in STOPS:
            gain=mean(idle['banks'][f'0/{t}/0/X']);gain_low=gain-radius
            if gain_low<=0:return None
            raw=sum(complex(mean(active['banks'][f'{d}/{t}/{w}/X']),mean(active['banks'][f'{d}/{t}/{w}/Y'])) for d in (0,1))/2
            z=raw/gain;rot=np.exp(1j*mu*t);point=float((rot*z).real)
            error=math.sqrt(2)*radius/gain_low+abs(raw)*radius/(gain_low*gain)+abs(z)*t*mur
            reads[str(t)]={'normalized_complex_return':[z.real,z.imag],'centered_cosine':point,'interval_99':[point-error,point+error],'gain_mean':gain,'gain_interval_99':[gain_low,gain+radius]}
        initial=reads['0']['interval_99']
        if not initial[0]<=1<=initial[1]:return None
        lo,hi=reads['1']['interval_99']
        if lo>1 or hi < -1:raise ArithmeticError('trace-calibrated echo excludes unitary envelope')
        eps=[math.acos(min(1.,hi)),math.acos(max(-1.,lo))]
        # Error propagation of cos(rest)*cos(q) uses separately measured q below.
        rows[str(w)]={'q':q,'rest_half_split_interval_99':rest,'envelope_phase_interval_99':eps,'returns':reads}
    return rows


def interval_product(a,b):
    q=[x*y for x in a for y in b];return [min(q),max(q)]


def spatial_probe(n,w,rng):
    emission,material,_=source_and_split('hot',False)
    moving,parked=np.diag(material).real
    wave=np.exp(2j*math.pi*w*np.arange(n)/n)/math.sqrt(n)
    incoming=np.eye(n)[:,0]
    selected=np.outer(wave,wave.conj())@incoming
    accepted=float(np.vdot(selected,selected).real)
    z=np.vdot(selected,np.roll(selected,-1))/accepted
    banks={}
    for axis,value in (('X',z.real),('Y',z.imag)):
        probabilities=[moving*accepted*(1+value)/2,moving*accepted*(1-value)/2,
                       moving*(1-accepted),parked,1-emission]
        banks[axis]=histogram(rng,probabilities,SHOTS)
    return {'banks':banks,'phase_interval_99':phase_decode(banks),
            'outcomes':['plus','minus','mode filter refused','parked','no emission']}


def audits():
    max_unitarity=0.;max_det=0.
    (rays,_),_=references()[0];blank,lower,upper=rays.T
    right,left=(lower+upper)/math.sqrt(2),(lower-upper)/math.sqrt(2)
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36);plus=(np.eye(36)+swap)/2
    demux=np.kron(projector(blank)+projector(left),projector(blank)+projector(right))@plus
    gather=np.kron(np.eye(6),projector(blank))@plus
    entry=np.column_stack((np.kron(right,blank),np.kron(left,blank)))
    split=np.column_stack((np.kron(blank,right),np.kron(left,blank)))
    full_register=max(float(np.max(abs(demux@entry-split/2))),float(np.max(abs(gather@split-entry/2))))
    if full_register>2e-12:raise ArithmeticError('same-source full-register divider/gather intertwiner failed')
    for level in range(3):
        g=route(level);n=len(g['cells'])
        for setting in (0.,math.sqrt(2)):
            _,phases,_=flight_coin(setting);mu=sum(phases)/2;a=(phases[1]-phases[0])/2
            for w in WINDINGS:
                q=2*math.pi*w/n;k=symbol(g,setting,w);u=4*k
                max_unitarity=max(max_unitarity,float(np.max(abs(u.conj().T@u-np.eye(2)))))
                centered=np.exp(1j*mu)*u
                max_det=max(max_det,abs(np.linalg.det(centered)-1))
                eps=math.acos(np.clip(math.cos(a)*math.cos(q),-1,1))
                if abs(np.trace(centered)/2-math.cos(eps))>1e-12:raise ArithmeticError('actual port symbol fails centered phase theorem')
    if max(max_unitarity,max_det)>2e-12:raise ArithmeticError('common code admission is not scalar-unitary')
    return {'full_source_register_intertwiner_residual':f'{full_register:.6e}',
            'unitary_admitted_symbol_residual':f'{max_unitarity:.6e}',
            'centered_det_residual':f'{max_det:.6e}',
            'admitted_amplitude_per_period':.25,
            'normalization_scope':'A common scalar admitted amplitude is checked on the full two-mode code at all measured momenta. It is not assumed for the passive full_sign_shell receiver.'}


def run():
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed);calibrations={str(s):local_calibration(s,rng) for s in (0.,math.sqrt(2))};levels={}
        for level in range(3):
            guide=route(level);n=len(guide['cells'])
            idle=acquire(guide,0.,'hot',False,rng);active=acquire(guide,math.sqrt(2),'hot',False,rng)
            space={str(w):spatial_probe(n,w,rng) for w in WINDINGS}
            if any(v['phase_interval_99'] is None for v in space.values()):raise ArithmeticError('spatial phase unresolved')
            comparisons={}
            for label,data,s in (('active',active,math.sqrt(2)),('idle',idle,0.)):
                rows=compare(data,idle,calibrations[str(s)],n)
                for w,row in rows.items():
                    qbox=space[w]['phase_interval_99'];a=row['rest_half_split_interval_99']
                    ac=[math.cos(x) for x in a];ac=[min(ac),max(ac)]
                    if a[0]<=0<=a[1]:ac[1]=1.
                    qc=[math.cos(x) for x in qbox];qc=[min(qc),max(qc)]
                    if qbox[0]<=0<=qbox[1]:qc[1]=1.
                    expected=interval_product(ac,qc);actual=row['returns']['1']['interval_99']
                    if actual[1]<expected[0] or expected[1]<actual[0]:raise ArithmeticError('held centered finite shell failed')
                    gamma=sum(row['rest_half_split_interval_99'])/2;phase=math.acos(np.clip(math.cos(gamma)*math.cos(row['q']),-1,1))
                    if not row['envelope_phase_interval_99'][0]<=phase<=row['envelope_phase_interval_99'][1]:raise ArithmeticError('measured envelope phase missed')
                    c1=row['returns']['1']['centered_cosine'];c2=row['returns']['2']['centered_cosine']
                    e1=(actual[1]-actual[0])/2;e2=(row['returns']['2']['interval_99'][1]-row['returns']['2']['interval_99'][0])/2
                    residual=c2-2*c1*c1+1;allow=e2+4*abs(c1)*e1+2*e1*e1
                    if abs(residual)>allow:raise ArithmeticError('centered second-time recurrence failed')
                    uncentered=row['returns']['1']['normalized_complex_return'][0]
                    uncentered_interval=[uncentered-e1,uncentered+e1]
                    row['held_cosine_forecast_99']=expected;row['second_time_cosine_residual_interval_99']=[residual-allow,residual+allow]
                    row['uncentered_real_return_interval_99']=uncentered_interval
                    row['uncentered_hits_centered_forecast']=not(uncentered_interval[1]<expected[0] or expected[1]<uncentered_interval[0])
                comparisons[label]=rows
            levels[str(level)]={'cells':guide['board'].cells,'nsites':n,'idle':idle,'active':active,'spatial':space,'comparisons':comparisons}
        controls={prep:acquire(route(0),math.sqrt(2),prep,read,rng) for prep,read in (('cold',False),('separate_delivery',False),('hot',True))}
        for prep,control in controls.items():
            if compare(control,levels['0']['idle'],calibrations[str(math.sqrt(2))],len(route(0)['cells'])) is not None:
                raise ArithmeticError('incoherent or absent source acquired an invented envelope frequency')
            control['frequency_decoder']='inconclusive: original source coherence not established'
        labs.append({'seed':seed,'local_calibrations':calibrations,'levels':levels,'controls':controls})
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',Path(law.__file__),HERE.parent/'emission_flight/__main__.py',HERE.parent/'emission_flight/source.py',HERE.parents[1]/'row_30/native_record/routing.py']
    comparisons=[(name,w,row) for lab in labs for level in lab['levels'].values() for name,rows in level['comparisons'].items() for w,row in rows.items()]
    summary={'finite_comparisons':len(comparisons),'held_moving_comparisons':sum(w!='0' for _,w,_ in comparisons),
             'uncentered_active_forecast_failures':sum(name=='active' and not row['uncentered_hits_centered_forecast'] for name,w,row in comparisons)}
    return {'schema':'oph.mv.source_matched_envelope_echo.v1','shots_per_guide_bank':SHOTS,'shots_per_local_calibration':CAL,'outcomes':['plus','minus','accepted orthogonal','divider refusal','wire timeout','no emission'],
            'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'audits':audits(),'summary':summary,'labs':labs,'result':'Measured common phase and common admission calibration give a positive finite envelope phase-shell chain on the same guided emitted excitation.',
            'scope':'Effective guided envelope and its measured phase records; no intrinsic source mass, proper-time/energy attachment or full OW09 filing clearance.'}


if __name__=='__main__':run_cli(__file__,run)
