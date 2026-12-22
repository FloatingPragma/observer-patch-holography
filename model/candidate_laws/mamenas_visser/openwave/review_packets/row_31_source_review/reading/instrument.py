"""Actual comparison, source-pilot, phase and locally coherent readings."""
import itertools
import math
import numpy as np
from ..bulk_dispersion import gate
from ..bulk_dispersion.bulk import BETA,gamma,binomial
from ...row_20.comparison_green.instrument import one_contact
from .source import folded_index
from .spectrum import layers,sweep

PILOTS=2**51
KINETIC_STARTS=2**60
LOCAL_STARTS=2**50
RADIAL_STARTS=2**30
LOG_BUDGET=math.log(2*2**20/.01)


def native_split(edge,theta):
    """Reduce all 37 native live sign/returned-colour outcomes at the selected angle."""
    eye=gate.EYE
    _,v=gate.commission(edge,theta/2)
    pre_a=np.diag([1,1,gate.phase_gate(np.pi/2,edge)])
    post_l=np.diag([1,1,gate.phase_gate(theta/2,edge)])
    post_r=np.diag([1,1,gate.phase_gate(theta/2-np.pi/2,edge)])
    initial=np.kron(eye,pre_a)@gate.CODE
    ops=[gate.EVEN@initial]
    keys=['positive_first_stop']
    for i,j,k,l in itertools.product((1,-1),range(3),(1,-1),range(3)):
        ca=((j==1)*eye+i*np.outer(gate.B,eye[j]))/2
        cb=((l==0)*eye+k*np.outer(gate.A,eye[l]))/2
        ops.append(np.kron(post_l,post_r)@np.kron(ca,cb)@np.kron(v,v)@gate.ODD@initial)
        keys.append(f'{i},{j};{k},{l}')
    idx=keys.index('-1,1;-1,0')
    grant=gate.CODE.T@ops[idx]
    assert np.linalg.norm(ops[idx]-gate.CODE@grant)<1e-13
    assert np.linalg.norm(sum(op.conj().T@op for op in ops)-eye)<1e-13
    even=np.array([0,1,1])/np.sqrt(2)
    odd=np.array([0,1,-1])/np.sqrt(2)
    actual=complex(np.vdot(odd,8*grant@odd)/np.vdot(even,8*grant@even))
    assert abs(actual-np.exp(1j*theta))<2e-13
    assert np.linalg.norm(64*grant.conj().T@grant-eye)<2e-13
    return actual,keys,np.array([np.linalg.norm(op@gate.B)**2 for op in ops])


def phase_bank(rng,phase,total,herald=False):
    counts={}
    for name,rate in [('X',math.cos(phase)),('Y',math.sin(phase))]:
        successes=binomial(rng,total,1/64) if herald else total
        plus=binomial(rng,successes,(1+rate)/2)
        counts[name]=[plus,successes-plus,total-successes]
    return counts


def angular_error(bank,expected):
    y,n,fail=bank['Y']
    signal=2*y/(y+n)-1
    bound=math.sqrt(2*LOG_BUDGET/(y+n))
    lo=math.asin(max(-1,signal-bound))
    hi=math.asin(min(1,signal+bound))
    assert lo<=expected<=hi
    return max(abs(expected-lo),abs(hi-expected))


def gate_standard(lab,cartridges):
    rng=np.random.default_rng([lab,701])
    data={}
    errors={};labels=[]
    for edge in sorted(cartridges):
        records={}
        for k in (1,2):
            theta=BETA*k/2
            actual,labels,word=native_split(edge,theta)
            b=phase_bank(rng,float(np.angle(actual)),KINETIC_STARTS,True)
            # The supplementary 37-word histogram has a declared fixed
            # probability grid. Equal half probabilities then use the same
            # seeded counting algorithm on distinct matrix-exponential builds.
            grid=10**12
            ticks=np.rint(grid*word/word.sum()).astype(np.int64)
            ticks[np.argmax(ticks)]+=grid-int(ticks.sum())
            b['left_words']=rng.multinomial(2**26,ticks/grid).tolist()
            records[str(k)]=b
            errors[k]=max(errors.get(k,0),angular_error(b,theta))
        phase=float(np.angle(gate.phase_gate(BETA/4,edge)))
        b=phase_bank(rng,phase,PILOTS)
        records['boundary_quarter']=b
        errors[0]=max(errors.get(0,0),angular_error(b,BETA/4))
        data[f'{edge[0]},{edge[1]}']=records
    return {'cartridges':data,'word_labels':labels,'half_angle_error':errors[1],
            'full_angle_error':errors[2],'boundary_error':errors[0]}


def source_bank(rng,h,escape,q):
    n=PILOTS
    hit=rng.binomial(n,h)
    esc=rng.binomial(n,escape)
    accepted=hit.copy()
    admissions=[]
    for _ in range(q):
        accepted=rng.binomial(accepted,.5)
        admissions.append(accepted.tolist())
    p=h/(2**q)
    aa=rng.binomial(n,p*(1-p))
    ab=rng.binomial(n,p/2)
    s=np.sqrt(np.clip((4.*ab-2.*aa)/n,0,2))
    # Each of two symmetric source plates is commissioned at the physical
    # half-angle. A studio measurement can bound its common spectral phase.
    target=-gamma(s)/2
    y=rng.binomial(n,(1+np.sin(target))/2)
    x=rng.binomial(n,(1+np.cos(target))/2)
    z=2*y/n-1
    tol=math.sqrt(2*LOG_BUDGET/n)
    lo=np.arcsin(np.maximum(-1,z-tol))
    hi=np.arcsin(np.minimum(1,z+tol))
    assert np.all((lo<=target)&(target<=hi))
    err=np.maximum(target-lo,hi-target)
    return s/np.sqrt(2),err,{'first_hits':hit.tolist(),'escapes':esc.tolist(),
           'surviving_flag_after_each_fair_contact':admissions,'AAminus':aa.tolist(),
           'BBminus':0,'ABminus':ab.tolist(),'source_half_Xplus':x.tolist(),
           'source_half_Yplus':y.tolist()}


def completed_column(rng,p):
    """One actual local full-period causal cone on a freshly localized radial launch."""
    j=min(3,len(p)-1)
    sites={j}
    gates=[]
    for first,theta in layers(len(p)):
        contacts=[(a,a+1) for a in range(first,len(p)-1,2) if a in sites or a+1 in sites]
        gates.extend(contacts)
        sites.update(site for edge in contacts for site in edge)
    accepted=LOCAL_STARTS;survivors=[]
    for _ in gates:
        accepted=binomial(rng,accepted,1/64)
        survivors.append(accepted)
    u=sweep(p)[:,j]
    positions=rng.multinomial(accepted,abs(u)**2/np.sum(abs(u)**2))
    Z=u[j]
    arms={}
    for name,sig in [('X',Z.real),('Y',Z.imag)]:
        grant=LOCAL_STARTS
        for _ in gates:grant=binomial(rng,grant,1/64)
        probs=np.array([(1+abs(Z)**2+2*sig)/4,(1+abs(Z)**2-2*sig)/4,(1-abs(Z)**2)/2])
        arms[name]=rng.multinomial(grant,probs/probs.sum()).tolist()+[LOCAL_STARTS-grant]
    return {'launch':j+1,'actual_interacting_edges':[[a+1,b+1] for a,b in gates],
            'survivors':survivors,'addresses_after_counted_period':positions.tolist(),
            'X_Y_plus_minus_other_abort':arms,'amplitude':[Z.real,Z.imag]}


def wave_measurements(rng,p,w):
    out=[]
    for v in w.T:
        mass=v*v
        density=rng.multinomial(RADIAL_STARTS,mass/mass.sum())
        odd=(v[:-1]-v[1:])**2/2
        # Each local odd read uses fresh independently prepared material.
        odds=rng.binomial(2**36,np.clip(odd,0,1))
        out.append({'fresh_positions':density.tolist(),'odd_on_each_edge':odds.tolist()})
    alive=2**36;whole=[alive]
    active=sum(len(range(start,len(p)-1,2)) for start,theta in layers(len(p)))
    for _ in range(active):
        alive=int(rng.binomial(alive,1/64))
        whole.append(alive)
    return {'standing_modes':out,'whole_originals_and_each_survivor':whole,
            'whole_log10_probability':-active*math.log10(64),'local_column':completed_column(rng,p)}


def fold_probe(lab,guides):
    rng=np.random.default_rng([lab,1281])
    half=len(guides[0])//2
    records=[]
    for axis,guide in enumerate(guides):
        for x in (-half,half,half+1):
            for direction in (-1,1):
                a,b=guide[folded_index(x,half)],guide[folded_index(x+direction,half)]
                probs=one_contact((a,b),1,0,"retained")
                counts=rng.multinomial(2**22,probs.ravel()/probs.sum())
                records.append([axis,x,direction,a,b,counts.tolist()])
    return records
