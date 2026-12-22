"""Finite six-level material writer, actual registered mean postings, and parity work reader."""
from functools import lru_cache
import math
import numpy as np
from scipy.optimize import brentq
from model.candidate_laws.mamenas_visser import candidate as law
from ...observer_metrology.mediated_exchange import instrument as meter

EDGE=(2,3)
PILOTS=2**48
SHOTS=2**34
PROBABILITY_GRID=10**12
LABS=(729911,729937)
I3=np.eye(3)
I9=np.eye(9)
SW=I9.reshape(3,3,9).swapaxes(0,1).reshape(9,9)
ODD=(I9-SW)/2


def rotate(s):
    ops=law.seam_kraus(EDGE,float(s))
    full=sum(ops)
    return full[:3,:3],full[3:,3:]


def eigensystem(R):
    vals,axes=np.linalg.eig(R)
    idx=[np.argmin(abs(vals-1)),np.argmax(np.angle(vals)),np.argmin(np.angle(vals))]
    v=axes[:,idx]
    assert np.linalg.norm(v.conj().T@v-I3)<2e-11
    return v,np.angle(vals[idx[1]])


def initial_purity():
    def gap(s):
        return 6*eigensystem(rotate(s)[0])[1]-math.pi
    setting=brentq(gap,math.sqrt(1/3+.5),math.sqrt(1+.5),xtol=1e-14)
    purity=setting**2-.5
    axial=(1+math.sqrt(6*purity-2))/3
    return setting,purity,np.array([axial,(1-axial)/2,(1-axial)/2])


def posting(rng,p,matched=False):
    notes=[]
    while True:
        count=[int(rng.binomial(PILOTS,x)) for x in p]
        a,b,c=count
        s=float(np.sqrt(np.clip(2*(2*c-a-b)/PILOTS,0,2)))
        notes.append({'minus':count,'s':s})
        if not matched or s==0:
            return s,notes


def outcomes(rng,n,p):
    probs=np.array(p,float)
    assert min(probs)>-2e-12 and abs(sum(probs)-1)<1e-10,(min(probs),sum(probs))
    probs=np.maximum(0,probs);probs/=sum(probs)
    # A fixed precision for seeded discrete sampling avoids a BLAS rounding
    # difference changing the native binomial algorithm at probability 1/2.
    ticks=np.rint(probs*PROBABILITY_GRID).astype(np.int64)
    ticks[int(np.argmax(ticks))]+=PROBABILITY_GRID-int(sum(ticks))
    return rng.multinomial(n,ticks/PROBABILITY_GRID).tolist()



def emitted(rng,n,shots):
    y=int(rng.binomial(shots,round(max(0,min(1,n)),12)))
    return [y,shots-y]


def writer(rng,park_visitor=False):
    target,purity,occupation=initial_purity()
    blank,(charged,charge_runs)=posting(rng,[.25]*3,True),posting(rng,[(1-purity)/2,.25,.5])
    s0,blank_runs=blank
    tr,trace_runs=posting(rng,[1/3,.25,.5])
    R0,R1=rotate(charged)
    frame,angle=eigensystem(R0)
    qframe,_=eigensystem(R1)
    D=(frame[:,:2]@frame[:,:2].conj().T)/2
    full_charge=qframe@np.diag(occupation)@qframe.conj().T
    assert abs(np.trace(full_charge@full_charge).real-purity)<1e-12
    assert abs(np.trace(D@D).real-.5)<1e-12 and np.linalg.norm(R1@full_charge@R1.conj().T-full_charge)<1e-12
    x,y=frame[:,:2].T
    vec=np.array([(np.kron(x,y)+sign*np.kron(y,x))/math.sqrt(2) for sign in (1,-1)]).T
    np.testing.assert_allclose(vec.conj().T@ODD@vec,np.diag([0,1]),atol=1e-12)
    def native_arm(s,n):
        return np.linalg.matrix_power(rotate(s)[0],n)
    out={}
    # Same native operation on both charged ends; neutral and parked use the
    # booked null. Unfiltered neutral uses its independent first raw posting.
    raw_null,raw_history=posting(rng,[.25]*3)
    settings={'neutral_neutral':(s0,s0,6),'charged_neutral':(charged,s0,6),
              'neutral_charged':(s0,charged,6),'charged_charged':(charged,charged,6),
              'three_visits':(charged,s0,3),'tracial_charge':(tr,s0,6),
              'unfiltered_neutral':(raw_null,s0,6),'parked_charge':(s0,s0,6)}
    if park_visitor:
        settings['charged_neutral']=(s0,s0,6)
        settings['neutral_charged']=(s0,s0,6)
    for name,(a,b,t) in settings.items():
        U=np.kron(native_arm(a,t),native_arm(b,t))
        next_mom=[];banks=[]
        for i in (0,1):
            w=U@vec[:,i]
            p=float((w.conj()@ODD@w).real)
            h=abs(vec.conj().T@w)**2
            residual=max(0.,1-sum(h))
            bins=outcomes(rng,SHOTS,[h[0],h[1],residual])
            banks.append({'even_odd_other':bins,'sharp_minus_plus':emitted(rng,p,SHOTS)})
            next_mom.append([float(h[0]),float(h[1]),residual,p])
        out[name]={'even_odd_other_and_sharp_odd_by_input':next_mom,'original':banks}
    # An incoherent delivery has the same one-port minima and an unresolved flux.
    dephased=(np.outer(np.kron(x,y),np.kron(x,y).conj())+np.outer(np.kron(y,x),np.kron(y,x).conj()))/2
    u=np.kron(native_arm(charged,6),I3)
    pd=float(np.trace(ODD@u@dephased@u.conj().T).real)
    assert abs(pd-.5)<2e-13
    report={'target':target,'purity':purity,'charged_population':occupation,'charged_runs':charge_runs,
            'null_runs':blank_runs,'unfiltered_null':raw_history,'tracial_runs':trace_runs,'six_visit_angle':6*angle,
            'workbench':EDGE,'prepared_arm_mismatch_from_D':float(np.max(abs(R0@D@R0.conj().T-D))),
            'contacts':out,'dephased_charged_minus_plus':emitted(rng,pd,SHOTS)}
    return report,frame,vec


def energy_meter(rng,frame):
    labs={}
    for name,n,angle in [('balanced',3,math.pi/2),('inverse',3,math.pi/2),('odd_read',6,math.pi),('park',3,math.pi/2)]:
        s,hand=meter.commission(1,angle,rng,flip=name=='inverse',park=name=='park',visits=n)
        branch=meter.maps(1,hand,frame)
        full_S=np.eye(4).reshape(2,2,4).swapaxes(0,1).reshape(4,4)
        vs=[(np.eye(4)[:,1]+sign*np.eye(4)[:,2])/math.sqrt(2) for sign in (1,-1)]
        K=branch[-1,-1][1][0]
        amp=np.array([v.conj()@K@v for v in vs])
        # True independent like-stock readiness for this physical link, which
        # has marginal D, and the actual mediator conditional on first minus.
        D=np.diag([.5,.5,0.]);M=I3/3
        proj=(I9-SW)/2
        rho=proj@np.kron(D,M)@proj
        mpost=np.trace(rho.reshape(3,3,3,3),axis1=0,axis2=2)/np.trace(rho)
        np.testing.assert_allclose(mpost,(I3+D)/4,atol=1e-13)
        q1=.25/3;q2=.25*(1-np.trace(mpost@mpost).real)/2;q=q1*q2
        pri=[(1-np.trace(h@h).real)/2 for h in (D,M,D,mpost)]
        readiness=[emitted(rng,v,PILOTS) for v in pri]
        trials=[]
        for j,v in enumerate(vs):
            firstneg=sum(float((v.conj()@branch[-1,b][0]@v).real) for b in (1,-1))
            nminus=float((v.conj()@branch[-1,-1][0]@v).real)
            first_minus_second_plus=1/4 if j==0 else 1/6
            assert abs(firstneg-1/3)<2e-13 and abs(firstneg-nminus-first_minus_second_plus)<2e-13
            yes=abs(amp[j])**2
            pr=[1-q1,q1*(1-firstneg),q1*firstneg*(1-q2),q*first_minus_second_plus,q*(nminus-yes),q*yes]
            trials.append({'theory':pr,'original':outcomes(rng,SHOTS,pr)})
        xy={}
        for k in (1,2):
            # Equal superposition of the even and odd material with orthogonal
            # reference marks keeps both one-port inputs D on every exposure.
            a,b=amp**k
            a*=q**(k/2);b*=q**(k/2)
            yes=(abs(a)**2+abs(b)**2)/2
            bank={}
            for axis,phase in [('X',1),('Y',1j)]:
                c=float(np.real(phase*a*b.conjugate()))
                bank[axis]=outcomes(rng,2**44,[(yes+c)/2,(yes-c)/2,1-yes])
            xy[str(k)]=bank
        px=emitted(rng,(1+hand[3].real)/2,SHOTS);py=emitted(rng,(1+hand[3].imag)/2,SHOTS)
        labs[name]={'calibration':s,'hand_XY':[px,py],'conditional_AB_self_ready':readiness,
                    'ready_factors':[q1,q2],'even_odd_bins':trials,'relative_eigenphase':float(np.angle(amp[1]/amp[0])) if name in ('balanced','inverse') else None,
                    'parity_raw_XY_by_working_links':xy}
    return labs
