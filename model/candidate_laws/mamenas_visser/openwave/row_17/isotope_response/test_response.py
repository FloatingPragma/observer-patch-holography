from itertools import permutations,product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as catalogue

from .all_sites import one,profile
from .composites import composite_factors,fractions_for,selected_faces
from .instrument import EDGES,Apparatus,angles,modes,stock


def test_chronological_full_cell_matches_five_incident_native_periods():
    xs=[.5]*12
    xs[0],xs[7],xs[9]=0.,1.,0.
    for rev in (False,True):
        from_native=angles([Apparatus().cycle(xs,"exact","cell",0,rev)])
        np.testing.assert_allclose(profile(xs,rev),from_native,atol=4e-15)


def test_curvature_geometry_including_both_orientations_on_every_edge():
    golden=(1+np.sqrt(5))/2
    for edge in EDGES:
        for direction in (edge,edge[::-1]):
            for s in (1/np.sqrt(6),2/np.sqrt(6)):
                for with_bracket in (True,False):
                    u=law.seam_unitary(law.cell_seam_terms(direction),s,commutator=with_bracket)
                    for k,c in enumerate((golden,1/golden)):
                        x,_=modes(u[3*k:3*k+3,3*k:3*k+3].real)
                        t=np.pi*c*s*np.sqrt(4+with_bracket*s*s)/20
                        assert abs(x-t)<4e-14


def test_true_copies_for_bookings_and_both_controlled_routes_stay_stationary():
    a=Apparatus()
    xs=(0.,1.,.5,.5)
    turns=np.concatenate([a.cycle(xs[:2],"east","edge",0),a.cycle(xs[2:],"east","edge",1)])
    for i,leg in enumerate(turns):
        unconditioned=np.zeros((6,6),complex)
        for b in (0,1):
            block=slice(3*b,3*b+3)
            theta,basis=modes(leg[b])
            for m in range(3):
                # Both routes for a fresh common random mode and its neighbour.
                for k in (m,(m+1)%3):
                    ray=leg[b] @ basis[:,k]
                    unconditioned[block,block]+=(xs[i] if b else 1-xs[i])*np.outer(ray,ray.conj())/6
        np.testing.assert_allclose(unconditioned,stock(xs[i]),atol=3e-15)
    identity=np.eye(36)
    swap=np.transpose(identity.reshape(6,6,36),(1,0,2)).reshape(36,36)
    for x,y in product((0.,.5,1.),repeat=2):
        measured=np.trace(np.kron(stock(x),stock(y)) @ swap).real
        assert abs(measured-np.trace(stock(x) @ stock(y)).real)<1e-14


def test_optimized_two_mark_scan_and_raw_daughter():
    data=json.loads((Path(__file__).parent/"RESULTS.json").read_text())
    f,g,links=selected_faces()
    assert links==3 and set(f).isdisjoint(g)
    for rev in (False,True):
        scores,_,count=one(1,1,0,rev,True)
        assert count==132
        # Exhaust opposite (0,1) placements directly in full native matrices.
        raw=0.;a=Apparatus()
        for i,j in permutations(range(12),2):
            xs=[.5]*12;xs[i],xs[j]=0.,1.
            lvl=angles([a.cycle(xs,"exact","cell",0,rev)])
            raw=max(raw,sum(max(row) if x==.5 else row[int(x)] for x,row in zip(xs,lvl,strict=True)))
        assert abs(raw-max(scores))<1e-12
    for lab in data["stationarity_and_sector"]["independent_census"].values():
        for bank in lab["six_catalogue_faces"].values():
            assert len(bank["nuclear_second_count_0_through_18"])==19
            assert bank["candidate_daughter_9"]==0 and bank["enrolled_parent_8"]==2**21
