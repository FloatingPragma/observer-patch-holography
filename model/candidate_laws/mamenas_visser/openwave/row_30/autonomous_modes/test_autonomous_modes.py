"""Independent finite-tensor, topology, and original-start audits of the late-time return."""
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_30.autonomous_modes import source
from model.candidate_laws.mamenas_visser.openwave.row_30.autonomous_modes.__main__ import (
    MODES, SHOTS, unpack,
)

HERE=Path(__file__).resolve().parent


def kron(items):
    result=np.array([1],complex)
    for item in items:
        result=np.kron(result,item)
    return result


def test_equal_order_pointwise_kernel_on_actual_nonsymmetric_native_words():
    # Directly compare all cluster-to-cluster amplitudes in a 3^4 Hilbert space.
    ops=[sum(law.seam_kraus(e,2**.5))[:3,:3] for e in ((0,1),(1,5),(3,8),(0,11))]
    vacuum=kron([source.BLANK]*4)
    U=kron(ops)
    lower=np.outer(source.BLANK,source.MARK.conj())
    for supports in ([(0,),(1,),(3,)], [(0,1),(1,3),(0,3)]):
        full=[]
        for target in supports:
            det=kron([lower if j in target else np.eye(3) for j in range(4)])
            row=[]
            for origin in supports:
                inp=kron([source.MARK if j in origin else source.BLANK for j in range(4)])
                val=np.vdot(U@vacuum,det@(U@inp))
                row.append(val)
                if target!=origin:
                    assert abs(val)<3e-14
            full.append(row)
        full=np.array(full)
        for q in range(len(supports)):
            v=np.exp(2j*np.pi*q*np.arange(len(supports))/len(supports))/np.sqrt(len(supports))
            assert abs(np.vdot(v,full@v)-np.trace(full)/len(supports))<4e-14


def test_negative_records_continue_through_actual_six_level_committed_service():
    # Three physical ports in one triplet. Enumerate every AB sign past a
    # first negative. This exercises noncommuting active turns on the retained pair.
    edges=((0,1),(1,5),(0,5),(1,5))
    ports=(0,1,5)
    vac=kron([source.BLANK]*3)
    mark=(kron([source.MARK,source.BLANK,source.BLANK])+
          1j*kron([source.BLANK,source.MARK,source.BLANK]))/np.sqrt(2)
    terms=[]
    for a,b in edges:
        i,j=ports.index(a),ports.index(b)
        swap=np.swapaxes(np.eye(27).reshape(3,3,3,27),i,j).reshape(27,27)
        active=sum(law.seam_kraus((a,b),2**.5))[:3,:3]
        pair=kron([active if k in (i,j) else np.eye(3) for k in range(3)])
        terms.append(((np.eye(27)+swap)/2,pair@(np.eye(27)-swap)/2))
    total=0.
    signed=0j
    count=0
    for signs in product((0,1),repeat=len(terms)):
        a,b=vac.copy(),mark.copy()
        for row,s in zip(terms,signs):
            a,b=row[s]@a,row[s]@b
        mass=(np.vdot(a,a).real+np.vdot(b,b).real)/2
        total+=mass
        signed+=np.vdot(a,vac)*np.vdot(mark,b)
        if any(signs):
            assert np.linalg.norm(a)<4e-14
            count+=int(sum(signs)>=2 and mass>1e-12)
        else:
            all_plus=np.vdot(mark,b)
    assert abs(total-1)<1e-13 and count>0
    assert abs(signed-all_plus)<5e-14


def test_two_excitation_gram_on_all_240_physical_ports():
    board,_,pairs,_,_=source.setup(0)
    outer=board.external
    inside=[(12*c+a,12*c+b) for a,b in law.LABELLING for c in range(board.cells)]
    def apply(S,sequence):
        X=S.copy()
        for a,b in sequence:
            cross=X[a,b]
            mid=(X[a]+X[b])/2
            mid[a]=mid[b]=0.
            X[a,:]=mid; X[b,:]=mid
            X[:,a]=mid; X[:,b]=mid
            X[a,b]=X[b,a]=cross
        return X
    def single(X):
        return apply(apply(apply(apply(X,inside),outer),inside[::-1]),outer)
    psi=np.zeros((board.n,board.n),complex)
    for j,(a,b) in enumerate(pairs):
        psi[a,b]=psi[b,a]=np.exp(2j*np.pi*j/len(pairs))/np.sqrt(2*len(pairs))
    forward=apply(apply(psi,inside),outer)
    full=single(psi); twice=single(full)
    c1=np.vdot(psi,full); c2=np.vdot(psi,twice)
    assert abs(c1-np.vdot(forward,forward))<1e-13
    assert abs(c2-np.vdot(full,full))<1e-13
    assert c2.real+1-2*c1.real**2 >= 1-c1.real**2-1e-12


def test_reconstruct_real_native_word_from_three_signs_and_check_every_count():
    r=json.loads((HERE/'results.json').read_bytes())
    assert r['summary']['moving_matched_to_rest']==72
    assert r['summary']['retained_moving_recurrences_rejected']==18
    for lab in r['labs'].values():
        for level,b in enumerate(lab['boards'].values()):
            board,ring,pairs,_,_=source.setup(level)
            n=len(ring)
            for width,d in b['ordinary'].items():
                streams=np.asarray([source.decode(v) for v in d['tape']['signs_minus_bits_aa_bb_ab']],int)
                pointer=0
                selected=set(pairs[:,:int(width)].ravel())
                accumulated={x:np.eye(3,dtype=complex) for x in selected}
                for sweep,group in source.itinerary(level):
                    for p,q,a,bb,_ in group:
                        aa,bbb,ab=1-2*streams[:,pointer:pointer+len(a)]
                        active=aa+bbb-2*ab>0
                        pointer+=len(a)
                        W=source.turn(p,q,0)
                        for ends in (a[active],bb[active]):
                            for site in selected.intersection(ends):
                                accumulated[site]=W@accumulated[site]
                assert pointer==streams.shape[1]
                local=[]
                for cluster in pairs[:,:int(width)]:
                    z=1
                    for site in cluster:
                        U=accumulated[site]
                        z*=np.vdot(U@source.BLANK,source.BLANK)*np.vdot(source.MARK,U@source.MARK)
                    local.append(z)
                np.testing.assert_allclose([np.mean(local).real,np.mean(local).imag],
                                           d['cuts']['2']['normalized_mean_XY'],atol=6e-13)
                for t in d['cuts'].values():
                    for q,m in t['moving'].items():
                        assert sum(m['native']['X'])==sum(m['native']['Y'])==SHOTS
                        assert all(lo<=0<=hi for lo,hi in m['native_minus_rest_XY_99'])
                for q in MODES:
                    lo,hi=d['spatial'][str(q)]['phase_99']
                    assert lo<=2*np.pi*q/n<=hi
            for mode in b['retained'].values():
                for t,runs in mode['signed_histories'].items():
                    for obs,data in runs.items():
                        neg=np.array([int(unpack(data[k]).sum()) for k in
                                      ('any_first_minus_then_plus','any_first_minus_then_minus')])
                        assert sum(neg)==data['first_minus_total']
                        assert sum(data['signed_all_starts'])==SHOTS
                        assert (neg+data['all_plus_then_signed']).tolist()==data['signed_all_starts']
                assert mode['cosine_recurrence_residual_99'][0]>1
