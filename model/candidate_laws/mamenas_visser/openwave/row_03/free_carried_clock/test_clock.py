import gzip
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import measure as m
from . import headline


def separate_maps():
    positive=np.zeros((108,108))
    for p,ports in m.NEAR.items():
        for q in ports:
            for dest in (p,q):
                positive[dest*9:(dest+1)*9,p*9:(p+1)*9]+=np.eye(9)/10
    t=m.matrices()
    return positive,2*t["encounter"]-positive,t


def test_geometric_stop_and_wrong_fixed_address():
    pos,act,channels=separate_maps()
    summed=np.zeros_like(pos);word=act/2
    for _ in range(50):
        summed+=word
        word=word@pos/2
    np.testing.assert_allclose(summed,channels["negative"],atol=2e-15)
    assert np.linalg.norm(channels["negative"]-act)>0.5
    assert np.max(abs(pos.sum(axis=0)-1))<1e-12


def test_face_inverse_and_nonparallel_axes():
    vectors=law.port_vectors()[1]
    opposite=[int(np.argmin(np.linalg.norm(vectors+x,axis=1))) for x in vectors]
    for e in law.LABELLING:
        for a,b in (e,e[::-1]):
            r=m.turn((a,b))
            np.testing.assert_allclose(m.turn((opposite[b],opposite[a])),r.T,atol=2e-14)
            theta=math.acos(np.clip((r.trace()-1)/2,-1,1))
            assert 0 < theta < 0.75
    def axis(b):
        a,c=vectors[[0,b]]
        return (math.sqrt(2)*(a+c)+np.cross(a,c))/4
    assert np.cross(axis(1),axis(5))[0]>.20


def test_full_mixed_stock_positive_and_negative():
    _,v=next(iter(m.donors().values()))
    clear=np.array([1,2,3])/math.sqrt(14)
    incoming=np.outer(np.r_[np.zeros(3),v],np.r_[clear,np.zeros(3)])
    for sign in (1,-1):
        k=law.seam_kraus((0,1),0 if sign==1 else math.sqrt(2))
        for a,b in ((0,1),(1,0)):
            rho=k[a]@((incoming+sign*incoming.T)/2)@k[b].T
            np.testing.assert_allclose(np.vdot(rho,rho).real,.25,atol=2e-14)
            reduced=(rho@rho.conj().T if a else rho.T@rho.conj())[3:,3:]
            expected=v if sign==1 else m.turn((0,1))@v
            np.testing.assert_allclose(4*reduced,np.outer(expected,expected),atol=2e-14)


def test_logged_stock_and_stationary_read():
    raw=json.loads(gzip.decompress((m.HERE/"counts.json.gz").read_bytes()))
    d=headline.decode(raw)
    for lab in d["labs"]:
        assert lab["tracked_parked_signs"][1]>110
        assert lab["tracked_undo_signs"]==[576,0]
        assert lab["weakest_peak_driven_donor_negative"]>0.13
        for lo,hi in lab["last_parked_ranges"].values():
            assert max(abs(hi-1/3),abs(lo-1/3)) < headline.ERROR
    for t in m.matrices().values():
        uniform=np.tile(np.eye(3).ravel()/36,12)
        np.testing.assert_allclose(t@uniform,uniform,atol=3e-14)
