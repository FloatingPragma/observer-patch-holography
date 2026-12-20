"""Audit the two temporal projections and the clock exclusion."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest

from ..chime import sphere
from . import law, wave_records as records, wave_step as step


def test_direct_projection_from_one_endpoint():
    """Evaluate the same two statistics by dense edge sums on a stored sphere."""
    info = json.loads((law.HERE/'records/L2-6093/home.json').read_bytes())
    t = info['passes']
    ids = [1, 2, (t-1)//4]
    expected = records.project(info, ids)
    words = sphere._codes(info).reshape(-1, t, 3).astype(int)
    edges = []
    flux = []
    for i, row in enumerate(info['partners']):
        for slot, j in enumerate(row):
            if i >= j:
                continue
            face = info['faces'][i]
            shared = set(face) & set(info['faces'][j])
            edges.append(next((a, b) for a, b in zip(face, face[1:]+face[:1])
                              if {a, b} == shared))
            code = words[i, :, slot]
            flux.append(code//3 % 3-code//27)
    delta = np.diff(flux, axis=1)
    u, v = np.array(edges).T
    curl = np.eye(1+max(u.max(), v.max()))[u]-np.eye(1+max(u.max(), v.max()))[v]
    x = np.arange(1, t-1)/(t-1)
    for k in ids:
        h = np.rint(2**24*np.sin(np.pi*x)**2*np.sin(2*np.pi*k*x))/2**24
        force = delta[:, 1:]@h
        previous = delta[:, :-1]@h
        w = curl@(curl.T@force)
        d = np.convolve(h, [1., -2., 1.])
        np.testing.assert_allclose([w@force, w@previous, (w@w)*(d@d)],
                                   list(map(float, expected[k])), atol=1e-12, rtol=1e-13)
    with pytest.raises(ValueError, match='transaction stream'):
        records.project(dict(info, records_sha256='wrong'), ids)


def test_same_signed_gains_cancel_and_slope_matters():
    left = (Q(1), Q(3), Q(2), Q(4), Q(0))
    right = (Q(-1), Q(0), Q(0), Q(1), Q(2))
    first = step.difference(left, right)
    assert first == (1, 2, 2)
    assert step.exclude(first, (Q(2), Q(-1), Q(-1))) == (Q(5, 3), 0)
    with pytest.raises(ValueError, match='not eliminated'):
        step.exclude(first, first)
    with pytest.raises(ValueError, match='strict separation'):
        step.exclude(first, (Q(2), Q(-2), Q(-1)))
    with pytest.raises(ValueError, match='strict separation'):
        step.exclude(first, (Q(-1), Q(3), Q(-1)))


def test_planted_step_and_error_direction():
    # A+(1-u)S-vT+gB vanishes at u=2, v=-1, g=1/2.
    c = dict(informative=True, mean=[1, 2], mean_error=[0, 0],
             gram=[.001, 0, .001], gram_error=[0, 0, 0])
    data = step.values(c, (Q(3), Q(1), Q(.001)))
    assert step.check_fit(data, Q(1, 2), 2, -1) == 0
    with pytest.raises(ValueError, match='misses'):
        step.check_fit(data, Q(1, 2), 2, 0)
    with pytest.raises(ValueError, match='inconsistent'):
        step.values(c, (Q(3), Q(1), Q(.002)))
    noisy = step.values(dict(c, mean_error=[.4, .4]), (Q(3), Q(1), Q(.001)))
    with pytest.raises(ValueError, match='misses'):
        step.check_fit(noisy, Q(1, 2), 2, -1)


def test_square_root_bound():
    for value in (Q(1, 10**17), Q(4, 3), Q(10**19), Q(7, 11)):
        upper = step.radius(value)
        target = 3*step.CUT**2*value
        assert (upper-Q(1, 1 << 60))**2 <= target < upper**2
