"""Six-level source, retained measurement and three-port interferometer checks."""
from itertools import combinations
import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from .medium import EDGES, STANDARDS, take, SEEDS
from .screening import SW, NEG, P0, ID, V


def run():
    q=[6*i+j for i in range(3) for j in range(3)]
    zero=0.
    for edge in EDGES:
        for order in (edge,edge[::-1]):
            ops=law.pair_kraus(law.seam_kraus(order,0.))
            for i,op in enumerate(ops):
                target=np.zeros((36,9))
                if i==0:target[q,:]=np.eye(9)
                zero=max(zero,float(np.max(abs(op[:,q]-target))))
    assert zero<1e-14
    tr=np.eye(3).ravel()/np.sqrt(3)
    cy=np.roll(np.eye(3),1,axis=0).ravel()/np.sqrt(3)
    F=np.outer(tr,tr)
    C=np.outer(cy,cy)
    S=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    sources={'trace':F,'cyclic':C,'dephased_trace':np.diag(np.diag(F)),
             'dephased_cyclic':np.diag(np.diag(C)),'independent':np.eye(9)/9}
    cycle=SW[0]@SW[1]
    parity={}
    err=0.
    for name,rho in sources.items():
        f,h=STANDARDS[name]
        for a,b in ((0,2),(1,3)):
            np.testing.assert_allclose(np.trace(rho.reshape((3,)*4),axis1=a,axis2=b),np.eye(3)/3,atol=1e-14)
        m,b=float(np.trace(S@rho)),float(np.trace(F@rho))
        parity[name]=[m,b]
        err=max(err,abs(f-m),abs(h-b))
        for perm in [ID,SW[1],SW[2]]:
            triple=perm@np.kron(rho,np.eye(3)/3)@perm.T
            err=max(err,abs(np.trace(cycle@triple)-f/3),abs(np.trace(P0@triple)-(1-f)/18))
    rng=np.random.default_rng(431219)
    z=rng.normal(size=(27,27))+1j*rng.normal(size=(27,27))
    rho=z@z.conj().T/np.vdot(z,z).real
    a,b=SW[:2]
    for X in (b,(cycle+cycle.T)/2):
        neg=NEG[0];pos=ID-neg
        for lhs,rhs in [(pos@rho@pos+neg@rho@neg,(rho+a@rho@a)/2),
                        (pos@X@pos-neg@X@neg,(a@X+X@a)/2)]:
            err=max(err,float(np.max(abs(lhs-rhs))))
    # A supplied, oriented phase standard calibrates the otherwise zero Y quadrature.
    omega=np.exp(2j*np.pi/3); start=np.zeros(27);start[5]=1
    phase=(start+omega.conjugate()*cycle@start+omega*cycle@cycle@start)/np.sqrt(3)
    oriented=complex(phase.conj()@cycle@phase)
    assert abs(oriented-omega)<1e-14 and err<1e-13
    phasebanks={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed+100)
        phasebanks[str(seed+100)]={key:[take(rng,[(1+v)/2,(1-v)/2]) for v in values]
             for key,values in {'oriented':[oriented.real,oriented.imag],'dephased':[0.,0.]}.items()}
    return {'cell_ordered_zero_booking_pair_channels':60,'largest_zero_channel_error':zero,
        'largest_source_and_signed_identity_error':float(err),'source_swap_and_fidelity':parity,
        'positive_orientation_standard':[oriented.real,oriented.imag],'orientation_counts':phasebanks}
