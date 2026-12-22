"""Check both the exact certificates and the matrices used by the Weave law."""
from itertools import combinations, permutations

import numpy as np

from ..chime import ports, sphere
from . import algebra as a, law


def test_reduction_and_bracket_ranks():
    p = a.PRIME
    assert (a.ROOT**2-5)%p == (a.I**2+1)%p == 0
    assert (2*a.Z**2-5-a.ROOT)%p == (a.Z*a.TWIST-a.ROOT)%p == 0
    assert np.array_equal(a.P@a.P%p, a.P)
    assert np.array_equal(a.Q@a.Q%p, a.Q)
    assert np.array_equal(a.N[ports.OPPOSITE], -a.N%p)
    assert np.array_equal(a.M[ports.OPPOSITE], -a.M%p)
    for j,k in combinations(range(12),2):
        assert a.lie_rank((j,k)) == (2 if ports.OPPOSITE[j]==k else 7)
    result = a.audit()
    assert result['rank_histograms']=={'1':{1:12},'2':{2:6,7:60},'3':{12:220}}
    assert result['face_rank']==12 and result['face_stabilizer']==3


def test_actual_contact_order_and_local_interior():
    assert tuple(law.FACE)==a.FACE
    for level in range(4):
        faces = sphere.sphere(level)
        colours = law.colours(level)[faces]
        labels = colours^np.roll(colours,1,axis=1)
        assert (np.sort(labels,axis=1)==[1,2,3]).all()
    for face in permutations(a.FACE):
        assert a.determinant(a.jacobian(face=face)) in (36,52)
        # Check by differentiating the actual forward products independently.
        def word(t):
            u = np.eye(5)
            for j,theta in enumerate(t):
                u = ports.pulse(face[j%3],theta)@u
            return u
        t = np.array(a.QUARTERS)*np.pi/2
        dx = 1.e-6
        jac = np.array([((word(t+e)-word(t-e))/(2*dx)).ravel() for e in dx*np.eye(12)])
        assert np.linalg.matrix_rank(jac,tol=1.e-7)==12
        # At identity the three directions are simply repeated.
        assert a.determinant(a.jacobian((0,)*12,face))==0


def test_turn_actions():
    group = a.turns()
    assert len(group)==60 and len({g[0] for g in group})==12
    angle = 2*np.pi/5
    for perm, word in group.items():
        u = np.eye(5)
        for p in word:
            u = ports.pulse(ports.OPPOSITE[p],-angle)@ports.pulse(p,angle)@u
        np.testing.assert_allclose(u@ports.H@u.conj().T,ports.H[list(perm)],atol=1.e-12)
        for axes in (ports.N,ports.M):
            rot = axes[list(perm)].T@axes/4
            np.testing.assert_allclose(np.linalg.det(rot),1,atol=1.e-12)
            np.testing.assert_allclose(axes@rot.T,axes[list(perm)],atol=1.e-12)


def test_reciprocal_algebra_on_four_homes():
    # Smallest simple connected cubic graph. End signs are forced opposite.
    edges = list(combinations(range(4),2))
    generators = np.zeros((len(edges),4,5,5),dtype=np.int64)
    for x,(u,v) in zip(generators,edges):
        h = a.H[a.FACE[(u^v)-1]]
        x[u],x[v] = h, -h%a.PRIME
    assert a.bracket_rank(generators)==4*12-1
    assert a.bracket_rank(generators[:1])==1


def test_cross_block_visibility_and_scalar_kernel():
    for t in (0.,.31,2*np.pi/5):
        phases = np.exp(1j*t*np.array([2,2,2,-3,-3]))
        answer = abs(law.TEST.conj()@(phases*law.PLUS))**2
        np.testing.assert_allclose(answer,[(1+np.cos(5*t))/2,(1-np.sin(5*t))/2])
    # A triplet-only input makes any relative phase invisible.
    assert np.allclose(abs(law.TEST.conj()[:,0]*phases[0])**2,.5)
