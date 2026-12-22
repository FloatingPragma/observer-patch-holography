"""Literal two-face tensor, exact enumeration of an escape, and saved measurements."""
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .__main__ import (DET, DIGITS, EDGES, GEOM, SHOTS, STOPS, arrangements,
                       multipoles, sector_outputs, swap_map, turn_site)


def test_six_site_contraction_against_the_full_matrix():
    rng = np.random.default_rng(9181)
    matrices = [np.linalg.qr(rng.normal(size=(3,3)))[0] for _ in range(6)]
    initial = np.kron(DET, DET)
    result = initial.reshape((3,)*6)
    full = np.eye(1)
    for index, u in enumerate(matrices):
        result = turn_site(result,u,index)
        full = np.kron(full,u)
    np.testing.assert_allclose(result.ravel(), full @ initial, atol=1e-15)
    left, right = [np.kron(a,np.kron(b,c)) for a,b,c in (matrices[:3],matrices[3:])]
    np.testing.assert_allclose(np.vdot(initial,result.ravel()),np.vdot(DET,left@DET)*np.vdot(DET,right@DET),atol=2e-15)


def test_permutation_reader_for_a_port_exchange_and_a_frozen_word():
    start = 1<<(EDGES[0][0])
    dist = {start:1.}
    steps = EDGES[:4]
    for i,j in steps:
        updated = {}
        for mask,p in dist.items():
            shifted = mask
            if bool(mask & (1<<i)) != bool(mask & (1<<j)):
                shifted ^= (1<<i) | (1<<j)
            for key,amount in ((mask,.75*p),(shifted,.25*p)):
                updated[key] = updated.get(key,0)+amount
        dist = updated
    array = np.zeros(4096)
    array[start] = 1
    for e in steps:
        array = .75*array + .25*array[swap_map(*e)]
        spec = law.seam_kraus(e,.73)
        for k in range(2):
            np.testing.assert_allclose(sum(v.conj().T @ law.SECTORS[k] @ v for v in spec),
                                       law.SECTORS[k],atol=1e-15)
    for mask,p in enumerate(array):
        assert p == dist.get(mask,0)


def test_same_endpoint_census_detects_a_sector_change():
    flip = np.roll(np.eye(6),3,axis=0)
    assert sector_outputs((flip,)) == (1,0)
    assert sector_outputs(law.seam_kraus(EDGES[0], .73)) == (0,1)


def test_shape_and_controls_are_held_on_real_disjoint_faces():
    r = json.loads(Path(__file__).with_name("results.json").read_bytes())
    for label,sites,word in arrangements():
        assert len(set(sites)) == 6
        assert sum(word) == {"nn":2,"pn":3,"pp":4}[label[:2]]
        marks = np.all(DIGITS == word,axis=1).astype(int)*SHOTS
        shape = multipoles(marks,sites)
        pos=GEOM[list(sites)]
        radial=pos[3:].mean(0)-pos[:3].mean(0)
        radial/=np.linalg.norm(radial)
        value=sum((c-1/3)*(3*(np.dot(radial,q)**2)-q@q) for c,q in zip(word,pos-pos.mean(0)))
        assert shape["face_axis"][0] <= value <= shape["face_axis"][1]
        for lab in r["labs"]:
            row=lab["preparations"][label]
            for t in STOPS:
                assert row["readers"][str(t)]["native"]["product_difference_interval"][0] == 0
                assert row["escape"][str(t)]["native_outside"]["inside_or_outside"] == [SHOTS,0]
            assert row["escape"]["9"]["exchange_ever_outside"]["outside_99"][0] > .99
