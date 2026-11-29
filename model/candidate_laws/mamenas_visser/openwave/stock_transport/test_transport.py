"""Independent checks of complete routing, arrival entanglement and the second-SWAP fringe."""
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.executable_model import federation
from model.experiments.mamenas_visser_formation.reference import operators
from .__main__ import BELL, PATH, N, bases, branches, receiver_frame, single_fringe


def test_independent_full_pair_kraus_and_arbitrary_entangled_qutrit():
    rng=np.random.default_rng(44101)
    psi=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
    psi/=np.linalg.norm(psi)
    blank=rng.normal(size=3)+1j*rng.normal(size=3)
    blank/=np.linalg.norm(blank)
    original=np.zeros((6,6,3),dtype=complex)
    original[3:,:3,:]=np.einsum("ar,b->abr",psi,blank)
    # Construct the 36-by-36 permutation from its definition on independent
    # pair labels. Apply every native two-port Kraus operation after the move.
    swap=np.zeros((36,36))
    for i,j in np.ndindex(6,6):
        swap[6*j+i,6*i+j]=1
    arrive=np.kron(np.diag([1]*3+[0]*3),np.diag([0]*3+[1]*3))
    for e in zip(PATH[:-1],PATH[1:]):
        for s in (-1,1):
            post=arrive@(np.eye(36)+s*swap)@original.reshape(36,3)/2
            ops=operators(e[0]%12,e[1]%12,int(s<0))
            qr=np.zeros((18,18),dtype=complex)
            for a in ops:
                for b in ops:
                    out=(np.kron(a,b)@post).reshape(6,18)
                    qr+=out.T@out.conj()
            full=np.zeros((6,3),dtype=complex)
            full[3:,:]=receiver_frame(e,"-" if s<0 else "+")@psi
            flat=full.ravel()
            np.testing.assert_allclose(qr,np.outer(flat,flat.conj())/4,atol=3e-15)


def test_four_unbiased_bases_witness_and_the_separable_control():
    funcs=bases()
    phi=BELL.ravel()
    effect=np.zeros((9,9),complex)
    for i,u in enumerate(funcs):
        np.testing.assert_allclose(u.conj().T@u,np.eye(3),atol=1e-14)
        for v in funcs[:i]:
            np.testing.assert_allclose(abs(u.conj().T@v)**2,np.full((3,3),1/3))
        for vec in u.T:
            state=np.kron(vec,vec.conj())
            effect+=np.outer(state,state.conj())
    np.testing.assert_allclose(effect,np.eye(9)+3*np.outer(phi,phi.conj()),atol=2e-14)
    mixed=np.eye(9)/9
    assert abs(np.trace(mixed@effect).real-4/3)<1e-13


def test_complete_native_path_and_every_original_start():
    x=json.loads(Path(__file__).with_name("results.json").read_text())
    b=federation(0)
    assert [int(k) for k in shortest_path(b.adjacency(),indices=0,unweighted=True)[list(PATH)]]==list(range(5))
    assert sum(i//12!=j//12 for i,j in zip(PATH[:-1],PATH[1:]))==1
    for n in range(1,5):
        paths=branches(n,"retained")
        for k in range(n+1):
            p=sum(np.vdot(psi,psi).real for _,pos,psi,_ in paths if pos==k)
            assert abs(p-2**(-min(k+1,n)))<2e-14
        for lab in x["labs"]:
            for arm,c in lab["propagation"][str(n)].items():
                for read in c["basis_banks"]:
                    assert sum(int(np.sum(hit)) for hit in read["history_counts"])==N
                low,high=c["unconditioned_arrivals"][1:]
                assert low<=(0 if arm=="delivered" else 2**-n)<=high
                f=c["arrived_reference_fidelity"]
                if arm=="erase":
                    assert f[1]<1/9<f[2]<1/3
                if arm=="retained":
                    assert f[1]>.99998


def test_fringe_matches_conditional_character_and_erases_on_which_site():
    for phase in (0,.28,np.pi/2,2.36,np.pi):
        same=(1+np.cos(phase))/4
        expected=np.array([[same,.5-same],[.5-same,same]])
        np.testing.assert_allclose(single_fringe(phase,"retained_unread"),expected,atol=2e-14)
        for op in ("which_site","ordinary_pair_service"):
            np.testing.assert_allclose(single_fringe(phase,op),np.full((2,2),.25),atol=2e-14)

