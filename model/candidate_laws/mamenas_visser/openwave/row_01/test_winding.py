"""Independent cyclic-permutation meter, orientation, and native-conjugation checks."""
import itertools
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .__main__ import boundary, cell_geometry, stocks


def test_trace_really_is_a_three_stock_cycle_and_has_no_vertex_phase_convention():
    xyz,faces=cell_geometry()
    stock=stocks(xyz)["positive"]
    perm=np.eye(27).reshape(3,3,3,27).transpose(1,2,0,3).reshape(27,27)
    for a,b,c in faces:
        phase=np.trace(stock[a]@stock[b]@stock[c])
        explicit=np.trace(perm@np.kron(np.kron(stock[a],stock[b]),stock[c]))
        np.testing.assert_allclose(phase,explicit,atol=2e-15)
        rays=[np.linalg.eigh(stock[i])[1][:,-1]*np.exp(0.37j*i) for i in (a,b,c)]
        np.testing.assert_allclose(phase, np.vdot(rays[0],rays[1])*np.vdot(rays[1],rays[2])*np.vdot(rays[2],rays[0]),atol=2e-15)
    assert not boundary(faces)
    assert boundary(faces[1:])


def test_every_local_unitary_and_real_stock_respects_the_conjugate_equality():
    xyz,_=cell_geometry()
    p=stocks(xyz)["positive"]
    for edge in law.LABELLING:
        for s in (0.,0.31,np.sqrt(2)):
            u=law.seam_kraus(edge,s)[0][:3,:3]
            for i in edge:
                a=u@p[i]@u.conj().T
                b=u@p[i].conj()@u.conj().T
                np.testing.assert_allclose(b,a.conj(),atol=1e-14)
                for h in xyz:
                    np.testing.assert_allclose(h@b@h,h@a@h,atol=1e-14)


def test_primitive_unit_half_surface_and_opposite_texture_are_resolved_from_counts():
    r=json.loads(Path(__file__).with_name("results.json").read_bytes())
    for lab in r["labs"]:
        first=lab["stops"]["0"]
        assert [first[k]["sphere"]["integer"] for k in ("positive","negative","supplied_unit","uniform")]==[2,-2,1,0]
        lo,hi=first["supplied_unit"]["hemisphere"]["turns_99"]
        assert lo<0.5<hi<1
        for k,p in itertools.product(("positive","negative"),range(12)):
            for name in ("linear","circular_plus","circular_minus","other_sector"):
                assert sum(first[k]["pointers"][p][name]["swap_words"])==r["shots"]
