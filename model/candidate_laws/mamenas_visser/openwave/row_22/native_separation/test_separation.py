"""Independent source, contact, unrestricted variational and two-wall checks."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from .instrument import SWAP, EYE, law
from .verify import check

HERE=Path(__file__).resolve().parent


def test_full_six_level_branch_with_a_spectator():
    q=np.array([.4,.5j,np.sqrt(.59)])
    q/=np.linalg.norm(q)
    # Correlate the transported qutrit with a spectator, using an off-diagonal complex frame.
    gamma=np.zeros((3,6),complex)
    gamma[:,3:]=np.roll(np.eye(3),1,axis=1)@np.diag(q)
    tau=law.SECTORS[0]/3
    rho=np.kron(np.outer(gamma.ravel(),gamma.ravel().conj()),tau)
    edge=(0,10); source=law.seam_kraus(edge,np.sqrt(2))
    unitary=sum(source)
    for sign in (-1,1):
        pre=np.kron(np.eye(3),(EYE+sign*SWAP)/2)
        after=law.channel([np.kron(np.eye(3),k) for k in law.pair_kraus(source)],pre@rho@pre)
        targets=(np.kron(law.SECTORS[1],law.SECTORS[0]),np.kron(law.SECTORS[0],law.SECTORS[1]))
        transported=gamma@unitary.T
        keep=np.kron(np.outer(transported.ravel(),transported.ravel().conj()),tau)/4
        for moved,ps in enumerate(targets):
            P=np.kron(np.eye(3),ps)
            gate=np.kron(np.eye(3),SWAP)
            np.testing.assert_allclose(P@after@P,gate@keep@gate if moved else keep,rtol=0,atol=1e-14)


def test_entangled_unrestricted_vacuum_replacement_bound():
    # Three noncommuting nearest-neighbour costs on four sites. Pin endpoints in a Bell pair.
    rng=np.random.default_rng(220971)
    terms=[]
    for j in range(3):
        X=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        x=(X+X.conj().T)/2
        terms.append((np.kron(np.eye(2**j),np.kron(x,np.eye(2**(2-j)))),np.ptp(eigvalsh(x))))
    H=sum(A for A,_ in terms)
    pairing=np.eye(2)/np.sqrt(2)
    V=np.stack([np.einsum("ad,bc->abcd",pairing,B).reshape(16)
                for B in np.eye(4).reshape(4,2,2)],axis=1)
    np.testing.assert_allclose(V.conj().T@V,np.eye(4),atol=1e-15)
    free=eigvalsh(H)[0];pinned=eigvalsh(V.conj().T@H@V)[0]
    assert 0<pinned-free<terms[0][1]+terms[2][1]


def test_receipt_and_two_distinct_link_readers():
    data=json.loads((HERE/"results.json").read_bytes())
    assert check(data)==72
    w=json.loads((HERE/"walls.json").read_bytes())
    assert w["two_wall_words_checked"]==364
    for lab in w["labs"]:
        for r,pair in lab["routing"].items():
            for arm in ("short","out_and_back"):
                path=pair[arm]["route"]; div={}
                for a,b,events in zip(path,path[1:],pair[arm]["sign_moved_per_offer"]):
                    assert all(m in (0,1) and s in (-1,1) for s,m in events)
                    assert sum(m for _,m in events)==1
                    div[a]=div.get(a,0)+1;div[b]=div.get(b,0)-1
                assert {str(i):v for i,v in div.items() if v}==pair[arm]["initial_minus_final_tag"]
        for k,result in lab["cooling"].items():
            for j,stats in result["cooling"].items():
                assert stats["wall_reads_unchanged"]==sum(stats["hot_remaining_counts_0_through_d"])==w["samples"]
                assert abs(stats["hot_remaining_rungs"]-int(k)/2**int(j))<1e-12
