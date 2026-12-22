"""Colour-encoded ordinary three-SWAP orbital gate and its complete branch instrument."""
import itertools
import math
import numpy as np
from scipy.optimize import brentq
from model.candidate_laws.mamenas_visser import candidate as law

BETA=law.THETA
EYE=np.eye(3)
F=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
EVEN=(np.eye(9)+F)/2
ODD=(np.eye(9)-F)/2
A,B,M=EYE
CODE=np.column_stack([np.kron(A,B),np.kron(M,B),np.kron(A,M)])
VECTORS=law.port_vectors()[0]
GENERATORS=law.generators(*law.port_vectors())


def physical_rotation(edge,s):
    return law.seam_unitary(law.seam_terms(*(GENERATORS[k%12] for k in edge)),s)[:3,:3].real


def angle(edge,s):
    a,b=VECTORS[np.array(edge)%12]
    return float(BETA*np.linalg.norm(s*(a+b)/4+s*s*np.cross(a,b)/8))


def commission(edge,alpha):
    s=brentq(lambda x:angle(edge,x)-alpha,0,np.sqrt(2.),xtol=2e-15)
    u=physical_rotation(edge,s)
    # A real cartridge basis puts the actual axial vector at M and exposes
    # the handed AB rotation. Sign follows the recorded direction of the pulse.
    axis=np.array([u[2,1]-u[1,2],u[0,2]-u[2,0],u[1,0]-u[0,1]])
    axis/=np.linalg.norm(axis)
    a=EYE[np.argmin(abs(axis))]
    a=a-axis*np.dot(axis,a)
    a/=np.linalg.norm(a)
    b=np.cross(axis,a)
    frame=np.column_stack([a,b,axis])
    actual=frame.T@u@frame
    np.testing.assert_allclose(actual,[[np.cos(alpha),-np.sin(alpha),0],
                                      [np.sin(alpha),np.cos(alpha),0],[0,0,1]],atol=3e-14)
    return s,actual


def phase_gate(target,edge):
    count=max(1,math.ceil(abs(target)/(np.pi/4)))
    if abs(target)<1e-15:
        return 1+0j
    setting,_=commission(edge,abs(target)/count)
    u=physical_rotation(edge,setting)
    ev=np.linalg.eigvals(u)
    z=ev[np.argmax(np.angle(ev))] if target>0 else ev[np.argmin(np.angle(ev))]
    assert abs(np.sort(abs(ev-1))[0])<1e-13
    return z**count


def branches(edge=(0,1),without_turn=False):
    """The two endpoint data exposures are internal readout cartridges.

    The actual edge carries the sharp comparison, including antipodal gateways.
    Both local cartridges are oriented to the same programmed triad.
    """
    s,v=commission(edge,BETA/2)
    if without_turn:
        v=EYE
    pre=np.diag([1,1,phase_gate(np.pi/2,edge)])
    post_a=np.diag([1,1,phase_gate(BETA/2,edge)])
    post_b=np.diag([1,1,phase_gate(BETA/2-np.pi/2,edge)])
    pre9=np.kron(EYE,pre)
    post9=np.kron(post_a,post_b)
    initial=pre9@CODE
    out={'even_stop':EVEN@initial}
    # Retaining dark-labelled ancilla u and reading its actual polarization k
    # after the sharp sign tau gives (<k|u>I+tau|u><k|)/2.
    for i,j,k,l in itertools.product((1,-1),range(3),(1,-1),range(3)):
        ca=((j==1)*EYE+i*np.outer(B,EYE[j]))/2
        cb=((l==0)*EYE+k*np.outer(A,EYE[l]))/2
        out[f'{i},{j};{k},{l}']=post9@np.kron(ca,cb)@np.kron(v,v)@ODD@initial
    grant=CODE.T@out['-1,1;-1,0']
    assert np.linalg.norm(out['-1,1;-1,0']-CODE@grant)<2e-14
    np.testing.assert_allclose(sum(w.conj().T@w for w in out.values()),EYE,atol=2e-14)
    expected=EYE.astype(complex)
    expected[1:,1:]+=(np.exp(1j*BETA)-1)*np.array([[1.,-1.],[-1.,1.]])/2
    if not without_turn:
        np.testing.assert_allclose(8*grant,expected,atol=4e-14)
    return out,s,grant


def programme_boards(board):
    # Whole-board gate: every carrier link is actually eligible for the sharp
    # data comparison; orientation/phase exposures use each endpoint's own
    # least-indexed internal auxiliary cartridge.
    receivers=[(i,min(q for q in board.neighbours[i] if q//12==i//12)) for i in range(board.n)]
    keys=sorted({(i%12,j%12) for i,j in receivers})
    worst=0.
    static={}
    for edge in keys:
        _,s,grant=branches(edge)
        static[str(edge)]=s
        worst=max(worst,float(np.linalg.norm(grant.conj().T@grant-EYE/64)))
    return receivers,static,worst


def acquire(lab,mutate=False):
    rng=np.random.default_rng(lab)
    words,s,grant=branches(without_turn=mutate)
    tests={'vacuum':A,'left':B,'right':M,'left_plus_right':(B+M)/np.sqrt(2),
           'left_plus_i_right':(B+1j*M)/np.sqrt(2),'vacuum_plus_left':(A+B)/np.sqrt(2)}
    labels=list(words)
    runs={}
    for tag,w in tests.items():
        prob=np.array([np.linalg.norm(k@w)**2 for k in words.values()])
        counts=rng.multinomial(2**23,prob/prob.sum())
        total=int(counts[labels.index('-1,1;-1,0')])
        result=8*grant@w
        # Independent original-start banks read either standard positions or
        # the imaginary interference between left and right (vacuum separate).
        coords=np.abs(result)**2
        yh=np.array([coords[0],abs(result[1]-1j*result[2])**2/2,abs(result[1]+1j*result[2])**2/2])
        runs[tag]={'words':counts.tolist(),'granted_position':rng.multinomial(total,coords/coords.sum()).tolist(),
                   'independent_Y_grants':int(rng.binomial(2**23,1/64))}
        ny=runs[tag]['independent_Y_grants']
        runs[tag]['Y_vacuum_plus_minus']=rng.multinomial(ny,yh/yh.sum()).tolist()
    return {'starts':2**23,'word_labels':labels,'registered_contrast':s,'preparations':runs,
            'grant_code_real_imag':np.stack((grant.real,grant.imag),axis=-1).tolist()}
