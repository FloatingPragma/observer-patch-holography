import json
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate
from . import verify


def test_sharp_transport_with_full_colour_system_and_coherent_control():
    # Build swap directly from computational basis indices. Work with all six slots and a spectator.
    n=6; F=np.zeros((n*n,n*n))
    for j in range(n):
        for k in range(n): F[n*k+j,n*j+k]=1
    I=np.eye(36);z=np.exp(2j*np.pi/3)
    G=np.kron(np.diag([1,1,1,z,z,z]),np.eye(n))
    V=np.zeros((2,6,6),dtype=complex);V[0,3:,0]=[1,1j,2];V[1,3:,1]=[-1j,3,1]
    V=V.reshape(2,36);V/=np.linalg.norm(V)
    for sign in (1,-1):
        K=candidate.pair_kraus(candidate.seam_kraus((0,1),0 if sign==1 else np.sqrt(2)))
        for j,ch in enumerate(K):
            a=V@(ch@(I+sign*F)/2).T
            b=V@(ch@(I+sign*G@F@G.conj().T)/2).T
            np.testing.assert_allclose(b,a*(z**(-1) if j==1 else 1),rtol=0,atol=2e-15)
        # Coherent marked addresses deliberately leave the sharp-source hypothesis.
        a=np.eye(36)[:,18];b=F@a;v=(a+b)/np.sqrt(2)
        assert np.isclose(np.vdot(v,F@v),1)
        assert np.isclose(np.vdot(v,G@F@G.conj().T@v),-.5)


def test_original_data_and_swapped_defect_mutation():
    h=Path(__file__).resolve().parent
    primary=json.loads((h/"results.json").read_bytes());extra=json.loads((h/"cut_pins.json").read_bytes())
    assert verify.check(primary,extra)==(40,396)
    import pytest
    with pytest.raises(AssertionError,match="endpoint charge"):
        verify.check(primary,extra,mutate=True)


def test_circular_material_and_coherent_phase_reference():
    q=Path(__file__).with_name("results.json")
    for row in json.loads(q.read_bytes())["loops"]["routes"]:
        R=np.array(row["rotation"])
        # A real axis and its oriented transverse plane give the actual circular input.
        n=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])
        n/=np.linalg.norm(n)
        axis=np.eye(3)[int(np.argmin(abs(n)))]
        a=axis-n*np.dot(n,axis);a/=np.linalg.norm(a)
        v=(a-1j*np.cross(n,a))/np.sqrt(2)
        U=np.exp(2j*np.pi/3)*R
        w=np.vdot(v,R@v)
        np.testing.assert_allclose([w.real,w.imag],row["circular_control"],atol=3e-12)
        # Directly compare the unobserved colour output and the switched fringe.
        rho=np.outer(v,v.conj())
        np.testing.assert_allclose(R@rho@R.T,U@rho@U.conj().T,atol=3e-12)
        assert abs(np.vdot(v,U@v)-w)>1
