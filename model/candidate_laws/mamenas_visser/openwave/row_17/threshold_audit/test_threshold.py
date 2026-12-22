import numpy as np
from scipy.sparse.csgraph import shortest_path
from model.executable_model import carrier
from .instrument import levels, route_tables, selected, transfer_and_interference


def test_real_fragment_routes_and_lower_edge():
    near,far,six,between=route_tables()
    assert near==[1,8,3] and len(far)==5 and between==6
    board=carrier.federation(2)
    fixed=[6,7,10,11]
    distances=shortest_path(board.adjacency(),indices=fixed,unweighted=True)
    for route in six:
        assert distances[:,route[-1]].min()>=3
        assert all(b in board.neighbours[a] for a,b in zip(route,route[1:]))
    assert not set(six[0])&set(six[1])
    basis,_=levels()
    prob,parity,energy=transfer_and_interference(tuple(near[:2]),basis,lower_pair=True)
    np.testing.assert_allclose([prob,parity,*energy],[.25,.5,1,0,0],atol=2e-14)


def test_fresh_delivery_cannot_carry_the_correlated_material():
    basis,_=levels()
    p,e=selected((1,8),basis)
    wrong,_=selected((1,8),basis,True)
    np.testing.assert_allclose(p,[.5,.25,.25],atol=2e-14)
    np.testing.assert_allclose(wrong,[.5,.5,0],atol=2e-14)
    assert e<2e-14
    _,sharp,_=transfer_and_interference((1,8),basis)
    _,read,_=transfer_and_interference((1,8),basis,True)
    np.testing.assert_allclose([sharp,read],[1,.5],atol=2e-14)
