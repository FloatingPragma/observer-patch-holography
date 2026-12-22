"""Controls for full-register selection, two-slot measurements and electrical topology."""
import math
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .headline import read
from .measure import PROJ, branches


def test_entangled_input_every_seam_and_three_full_register_services():
    rng=np.random.default_rng(910499)
    v=rng.normal(size=36)+1j*rng.normal(size=36)
    v=PROJ[1]@(v/np.linalg.norm(v))
    frames=[np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0] for _ in range(2)]
    readframe=np.zeros((6,6),complex)
    readframe[:3,:3],readframe[3:,3:]=frames
    false_matches=[]
    for edge in law.LABELLING:
        for s in (0,.41,math.sqrt(2)):
            u=sum(law.seam_kraus(edge,s))
            proj=readframe.conj().T@u
            y=(np.kron(proj,proj)@v).reshape(6,6)
            assert np.max(abs(y.diagonal()))<1e-14
            false_matches.append(sum(abs(y[3*a+j,3*a+(j+1)%3])**2 for a in range(2) for j in range(3)))
    assert min(false_matches)>1e-4


def test_negative_sign_alone_admits_all_three_loads_exactly():
    m=branches(np.eye(6)/6,"retained","cartesian")
    signed=m[::2].sum(axis=0)
    accepted=sum(signed[i,i] for i in range(3))
    assert np.allclose(signed.sum((0,1)),[[3/36,4.5/36],[4.5/36,3/36]])
    assert np.allclose(accepted,[[0,1.5/36],[1.5/36,0]])
    assert np.allclose(accepted.sum(),1/12)


def test_measured_controls_and_true_crossings():
    data=read()
    for lab in data["stations"]:
        native=lab["sources"][0]
        assert native["fixed"]["nonunit"][2]<4e-5
        assert native["moving"]["double_half"][1]<.5<native["moving"]["double_half"][2]
        assert native["moving"]["persistent_double_half"][2]<4.1e-5
        phase=native["phases"]
        assert [phase[k]["winding_if_closed"] for k in
                ("total","rotor_off","rotor_double","rotor_reversed","against_full")]==[1,0,2,-1,-1]
        assert phase["left"]["winding_if_closed"] is None
        assert phase["left_during_crossing"]["end_real"][1]<-.97
        for detector in ("clock","force"):
            assert native["field"]["retained"][detector][1]<.1<native["field"]["retained"][detector][2]
            assert native["field"]["source_off"][detector][2]<.001
        wrong=next(s for s in lab["sources"] if s["source"]=="isotropic" and s["approach"]=="delivered")
        assert wrong["fixed"]["nonunit"][1]<.5<wrong["fixed"]["nonunit"][2]
        assert wrong["phases"]["total"]["winding_if_closed"] is None
