"""Finite memory, switching, record replay and the geometric control."""
import json
from pathlib import Path

import numpy as np
import pytest

from ..chime import sphere
from ..unison.round_screen import geometry, law
from . import counter, read


@pytest.mark.parametrize("level", [0, 1, 2, 3])
def test_finite_memory_and_edge_bound(level):
    c = geometry.chart(sphere.sphere(level))
    cap = counter.capacity(c)
    h = law.H
    m = np.sqrt(1.5)/(2*c.radius)
    assert (cap-1)*2*h*m < 1 <= cap*2*h*m
    q = np.zeros_like(c.area, dtype=int)
    one = q+1
    for _ in range(cap):
        q = counter.step(c, q, one)
    assert np.all(q == cap)
    initial = q.copy()
    rng = np.random.default_rng(7)
    for _ in range(100):
        prev = q
        q = counter.step(c, q, rng.integers(2, size=len(q)))
        assert np.max(np.abs(q-prev)) <= 1
        counter.check(c, (1-q/(2*cap))[None, :])
    for _ in range(cap):
        initial = counter.step(c, initial, one-1)
    assert not initial.any()


def test_replay_and_dense_stiffness():
    folder = Path(__file__).parent/'records'/'L1-41502'
    log, tape, _, _ = read.receive(folder)
    c = geometry.chart(log['faces'])
    G, m2 = read.matrices(c)
    r = tape['rate'][:, :, 1]
    d = counter.replay(c, r)
    limits = counter.check(c, d)
    q = np.zeros(len(c.area), dtype=int)
    a, b = c.edges.T
    u = np.sqrt(c.area)
    for j, share in enumerate(d):
        np.testing.assert_array_equal(share, 1-q/(2*counter.capacity(c)))
        q = counter.step(c, q, (r[j]**2 >= 6).astype(int))
        V = m2*share + (G.T@(G@(u*share)))/(4*u)
        K = G.T@(((share[a]+share[b])/2)[:, None]*G) + np.diag(V)
        assert np.linalg.eigvalsh(K)[0] >= limits['frozen_lower']-1e-12
        assert law.H**2*np.linalg.eigvalsh(K*share[:, None]**.5*share**.5)[-1] <= limits['max_step_bound']


def test_uniform_switch_is_not_static_stability():
    c = geometry.chart(sphere.sphere(0))
    G, m2 = read.matrices(c)
    # Even nonconstant sector. The highest eigenspace is antipodally odd.
    eig, V = np.linalg.eigh(G.T@G)
    eligible = (np.linalg.norm(V[c.opposite]-V,axis=0)<1e-10) & (eig>1e-8)
    assert sum(eligible)==5
    k = eig[eligible].mean()+m2
    assert abs(k-9.99397817)<1e-7
    q = np.zeros(len(c.area), dtype=int)
    evolution = np.eye(2)
    for b in (0, 1, 0):
        assert np.ptp(q) == 0
        h = law.H*(1-q[0]/(2*counter.capacity(c)))
        K = np.array([[1,0],[-h*k/2,1]])
        step = K @ np.array([[1,h],[0,1]]) @ K
        assert abs(np.trace(step)) < 2
        evolution = step @ evolution
        q = counter.step(c,q,np.full_like(q,b))
    assert not q.any()
    np.testing.assert_allclose(np.linalg.det(evolution), 1., atol=1e-12)
    assert np.trace(evolution) < -2.001


def test_counter_gains_and_gap_transfer():
    result = json.loads(Path(counter.__file__).with_suffix('.json').read_text())
    assert len(result['trials']) == 8
    assert all(t['late_gain']>0 for t in result['dipole'])
    assert result['waves']['selected'] == .525
    assert result['waves']['test_gain'] < -54
    for trial, dipole, wave in zip(result['trials'], result['dipole'], result['waves']['rows'], strict=True):
        assert trial['key']==dipole['key']==wave['key']
        assert trial['receipts'][0]['active_sha256']==dipole['active']==wave['active']
