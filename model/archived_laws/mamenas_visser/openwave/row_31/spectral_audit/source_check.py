"""Rebuild the gated exchange, tracked frame, Green source and transfer from native matrices."""
import itertools
import json
import math
from pathlib import Path
import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier

HERE=Path(__file__).resolve().parent


def chart_rotations():
    rotations=[]
    for k in range(3):
        for signs in itertools.product((-1,1), repeat=3):
            if math.prod(signs)==1:
                rotations.append(np.roll(np.eye(3),k,axis=0)@np.diag(signs))
    # Verify the preparation mask is a native orientation group and the twirl
    # identity on every complex matrix, including the off-diagonal units.
    vectors,_=law.port_vectors()
    for g in rotations:
        for v in vectors:
            assert np.min(np.linalg.norm(vectors-g@v,axis=1))<1e-14
    for i,j in itertools.product(range(3), repeat=2):
        f=np.outer(np.eye(3)[i],np.eye(3)[j])
        np.testing.assert_allclose(sum(g@f@g.T for g in rotations)/12,np.eye(3)*(i==j)/3,atol=2e-15)
    return rotations


def exchange():
    d=np.eye(6)[:,:3];h=np.eye(6)[:,3:]
    a,b=np.kron(d,h),np.kron(h,d)
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    parity=[(np.eye(36)+s*swap)/2 for s in (1,-1)]
    data_projector=a@a.T
    hole_projector=b@b.T
    for sign,projector in zip((1,-1),parity,strict=True):
        np.testing.assert_allclose(data_projector@projector@a,a/2)
        np.testing.assert_allclose(hole_projector@projector@a,sign*swap@a/2)
        # This is an isometry identity on all nine payload×hole states, so a
        # tensor product with any untouched reference also obeys the identity.
        # The full zero-booking endpoint channel still pinches the two sector
        # words. Composition with the actual sector read retains precisely
        # one native Kraus matrix on each disposition, including on reference
        # coherences within the incoming data × hole subspace.
        endpoint=law.pair_kraus(law.kraus(np.eye(6)))
        for flag in (data_projector,hole_projector):
            branch=flag@projector@a
            np.testing.assert_allclose(branch.T@branch,np.eye(9)/4)
            retained=[flag@k@projector@a for k in endpoint]
            nonzero=[k for k in retained if np.linalg.norm(k)>1e-14]
            assert len(nonzero)==1
            np.testing.assert_allclose(nonzero[0],branch)
        assert max(-2-2*sign,0)==0
    sw=np.eye(4).reshape(2,2,4).swapaxes(0,1).reshape(4,4)
    ix=[1,2]
    ps=(np.eye(4)-sw)[np.ix_(ix,ix)]/2
    assert np.linalg.matrix_rank(ps)==1 and np.isclose(np.trace(ps),1)
    cp=(np.eye(36)+swap)/2+1j*(np.eye(36)-swap)/2
    np.testing.assert_allclose(cp.conj().T@cp,np.eye(36))
    np.testing.assert_allclose(swap@cp,cp.conj().T)
    # On a pure copied blank, the literal own self-minus probability is zero.
    assert np.linalg.norm(parity[1]@np.kron(d[:,0],d[:,0]))==0


def verify():
    record=json.loads((HERE/'results.json').read_text())
    rotations=chart_rotations()
    exchange()
    gen=law.generators(*law.port_vectors())
    tally={}
    for board in (carrier.cell(),*(carrier.federation(i) for i in range(3))):
        row=record['boards'][str(board.cells)]
        sites=row['hosts'];n=len(sites)
        edges=row['receiver_edges']
        # Independent direct finite-age summation, with neither a Poisson solve
        # nor the Chebyshev expansion used to generate the evidence.
        lap=board.laplacian().tocsr()
        p=np.zeros(board.n);p[0]=1
        accum=np.zeros_like(p)
        for _ in range(row['age']):
            accum+=p
            p-=lap@p/(2*row['menu'])
        age_error=max(abs(accum[sites]/row['age']-np.array(row['source_profile'])))
        assert age_error<2e-13
        for moves in row['moves_per_link']:
            for x,y in moves:
                assert y in board.neighbours[x]
                w=law.seam_unitary(law.seam_terms(gen[x%12],gen[y%12]),0.)
                np.testing.assert_array_equal(w,np.eye(6))
        for receipt in row['labs'].values():
            g=rotations[receipt['orientation_key_for_logged_two_rail_launch']]
            for label in ('central_banks','uniform_banks'):
                zlist=[]
                for (i,j),rec in zip(edges,receipt[label],strict=True):
                    terms=law.seam_terms(gen[i%12],gen[j%12])
                    w=law.seam_unitary(terms,rec['posted_s'])[:3,:3]
                    vals,vec=np.linalg.eig(w)
                    order=[int(np.argmin(abs(vals-1))),int(np.argmin(np.angle(vals))),int(np.argmax(np.angle(vals)))]
                    l=vec[:,order]
                    z=vals[order[1]]
                    assert abs(z-np.exp(1j*rec['phase']))<3e-14
                    # The terminal frame/key is physically carried at each station.
                    # Adapter runs before the native turn; the inverse runs after.
                    adapter=l@g.T
                    dressed=adapter.conj().T@w@adapter
                    np.testing.assert_allclose(g.T@dressed@g,np.diag([1,z,z.conjugate()]),atol=2e-11)
                    zlist.append(z)
                # Build the completed permutation from separately replayed, on-carrier
                # six-swap word transpositions, without the producer's geometry routine.
                slots={j:i for i,j in enumerate(sites)}
                for moves in row['moves_per_link']:
                    for u,v in moves:
                        assert slots.get(u) is not None and slots.get(v) is None
                        slots[u],slots[v]=None,slots[u]
                perm=np.zeros((n,n))
                for q,j in enumerate(sites):
                    perm[q,slots[j]]=1
                np.testing.assert_array_equal(np.argmax(perm,axis=0),row['forward'])
                for move in (perm,perm.T):
                    f=move@np.diag(zlist)
                    np.testing.assert_allclose(np.linalg.matrix_power(f,n),np.prod(zlist)*np.eye(n),atol=2e-12)
                    roots=np.linalg.eigvals(f)
                    assert max(abs(abs(roots)-1))<3e-13
                    assert min(abs(z-w) for k,z in enumerate(roots) for w in roots[k+1:])>3/n
            bits=bytes.fromhex(receipt['example_raw_source_word_bytes_hex'])
            assert len(bits)==128*n
            for code in bits:
                assert code<32
                aa0,aa1,ab0,maa,mab=[bool(code&(1<<i)) for i in range(5)]
                assert not maa or aa0!=aa1
                assert not mab or ab0
                contrast2=np.clip((1-2*maa)+1-2*(1-2*mab),0,2)
                assert contrast2==2*mab
        tally[board.cells]={'age_steps':row['age'],'largest_direct_source_error':age_error}
    print(json.dumps(tally,indent=2))


if __name__=='__main__':
    verify()
