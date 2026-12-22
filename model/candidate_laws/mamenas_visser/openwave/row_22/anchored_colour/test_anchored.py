"""Independent construction of the pinned finite source and its two work settings."""
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigh

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.mediated_exchange import instrument
from model.candidate_laws.mamenas_visser.openwave.row_22.anchored_colour import measure, spectrum, verify

HERE = Path(__file__).resolve().parent


def dense(n, local_dimension):
    eye = np.eye(local_dimension)
    u, w = eye[:, 0], eye[:, 1]
    v = (12*u+5*w)/13
    exchange = np.eye(local_dimension**2).reshape(local_dimension, local_dimension, -1)
    odd = (np.eye(local_dimension**2) - exchange.swapaxes(0,1).reshape(local_dimension**2,-1))/2
    free = (eye-np.outer(u,u))/2
    pin = (eye-np.outer(v,v))/2
    matrix = np.zeros((local_dimension**n,)*2)
    def insert(op, site, width):
        return np.kron(np.eye(local_dimension**site), np.kron(op, np.eye(local_dimension**(n-site-width))))
    for i in range(n):
        matrix += insert(free,i,1)
        if i+1<n:
            matrix += insert(odd,i,2)
    return matrix+insert(pin,0,1)+insert(pin,n-1,1)


def test_independent_pinned_projectors_and_first_excited_gap():
    data = json.loads((HERE/"records.json").read_bytes())
    for dim, sizes in [(2,range(1,8)), (3,range(1,5))]:
        for n in sizes:
            lower,upper = map(F,data["interval_work_bounds"][str(n)])
            low,second = eigh(dense(n,dim),subset_by_index=[0,1],eigvals_only=True)
            assert float(lower)-1e-13 < low < float(upper)+1e-13
            assert second > .5-1e-13


def test_live_calibrated_code_and_odd_sign_control():
    # Use the source's six-slot zero-post channel and independently contract the
    # existing two-sign interference operation, including both operator parities.
    p, q = law.seam_kraus((0,1),0.)
    assert np.array_equal(p+q,np.eye(6))
    u, w = np.eye(3)[:,:2].T
    v = (12*u+5*w)/13
    swap6 = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    lift = lambda x: np.r_[x, [0.,0.,0.]]
    parity = (np.eye(36)-swap6)/2
    ab = np.kron(lift(u),lift(v))
    odd = np.kron(lift(u),lift(w))-np.kron(lift(w),lift(u))
    np.testing.assert_allclose(parity@odd,odd)
    assert np.isclose(ab @ parity @ ab,25/338)
    assert np.linalg.norm(parity@np.kron(lift(v),lift(v)))<1e-15
    _, hand = instrument.commission(1,np.pi/2,np.random.default_rng(221773))
    maps = instrument.maps(1,hand,np.eye(3))
    # Compare the coherent, unnormalized accepted MINUS/MINUS transfer with the
    # sign-resolving two-data theory on arbitrary complex inputs in this code.
    _, returns = maps[(-1,-1)]
    z = hand[-1]
    k = ((z*np.eye(4)+instrument.SWAP)/12)
    np.testing.assert_allclose(returns[0], k, atol=2e-12)


def test_each_meter_and_detected_erasure():
    v = json.loads(gzip.decompress((HERE/"vectors.json.gz").read_bytes()))
    for n in range(1,20):
        a,b = measure.interval_meters(n,tuple(v[str(n)]))
        assert sum(a+b)==spectrum.certify(n,v[str(n)])[1]
    with pytest.raises(ValueError,match="parity readings"):
        verify.verify(json.loads((HERE/"records.json").read_bytes()),True)
