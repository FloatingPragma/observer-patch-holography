import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..native_energy_transfer.__main__ import references
from .__main__ import CYCLES,contrast,mode,SWAP


def local_apply(factor,op,a,b,n):
    rank=factor.shape[1]
    tensor=factor.reshape((3,)*n+(2,rank))
    tensor=np.moveaxis(tensor,(a,b),(0,1))
    shape=tensor.shape
    tensor=(op@tensor.reshape(9,-1)).reshape(shape)
    return np.moveaxis(tensor,(0,1),(a,b)).reshape(factor.shape)


def purity(factor,a,n):
    tensor=factor.reshape((3,)*n+(2,factor.shape[1]))
    matrix=np.moveaxis(tensor,a,0).reshape(3,-1)
    reduced=matrix@matrix.conj().T
    return float(np.trace(reduced@reduced).real/np.trace(reduced).real**2)


def contact(branches,edge,a,b,n,sector):
    # Exact marginalization of independent fresh AA/BB signs conditional on
    # each actual preceding primary branch, including the both-minus setting.
    f=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    plus=(np.eye(9)+f)/2;minus=(np.eye(9)-f)/2
    u=sum(law.seam_kraus(edge,np.sqrt(2)))[3*sector:3*(sector+1),3*sector:3*(sector+1)]
    active=np.kron(u,u)@minus
    result=[]
    for factor in branches:
        both_minus=(1-purity(factor,a,n))*(1-purity(factor,b,n))/4
        for probability,op in ((1.,plus),(both_minus,minus),(1-both_minus,active)):
            out=np.sqrt(max(0.,probability))*local_apply(factor,op,a,b,n)
            if np.linalg.norm(out)>1e-14:result.append(out)
    return result


def test_actual_public_signs_and_self_stock_purities_through_a_complete_cycle():
    n=4;cycle=CYCLES[n];sector=0;m,_=references()[0][sector];g,e=m[:,0],m[:,1]
    initial=(np.kron(np.kron(g,g),[1,0])+np.kron(np.kron(e,g),[0,1]))/np.sqrt(2)
    branches=[]
    for sign in (1,-1):
        u=sum(law.seam_kraus((0,1),0. if sign==1 else np.sqrt(2)))
        k=np.kron(u@law.SECTORS[sector],u@law.SECTORS[sector])@(np.eye(36)+sign*SWAP)/2
        psi=(np.kron(k,np.eye(2))@initial).reshape(6,6,2)
        factor=[]
        for source_basis in range(6):
            for_receiver=psi[source_basis,3*sector:3*(sector+1),:]
            columns=[]
            for ref in (0,1):
                vector=for_receiver[:,ref]
                full=vector
                for _ in range(n-1):full=np.kron(full,g[3*sector:3*(sector+1)])
                columns.append(full)
            factor.append(np.stack(columns,axis=1).reshape(-1))
        factor=np.stack(factor,axis=1)
        if np.linalg.norm(factor)>1e-14:branches.append(factor)
    branches=contact(branches,(cycle[0],cycle[1]),0,1,n,sector)
    for offset in (1,0):
        for a in range(offset,n,2):
            b=(a+1)%n
            branches=contact(branches,(cycle[a],cycle[b]),a,b,n,sector)
    assert abs(sum(np.linalg.norm(v)**2 for v in branches)-1)<1e-12
    g3=g[:3];e3=e[:3];vacuum=g3
    for _ in range(n-1):vacuum=np.kron(vacuum,g3)
    for winding in range(n//2):
        spatial=np.zeros(3**n,complex)
        for j,amplitude in enumerate(mode(n,winding)):
            v=np.array([1.+0j])
            for site in range(n):v=np.kron(v,e3 if site==j else g3)
            spatial+=amplitude*v
        first=np.kron(vacuum,[1,0]);last=np.kron(spatial,[0,1])
        actual=2*sum(np.sum((last.conj()@v)*np.conj(first.conj()@v)) for v in branches)
        np.testing.assert_allclose(actual,contrast(n,winding,'native',1),rtol=0,atol=2e-12)
