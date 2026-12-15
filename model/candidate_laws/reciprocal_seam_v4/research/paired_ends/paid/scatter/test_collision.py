"""Audit the collision independent of the fit and the count simulator."""

import numpy as np
import pytest
from scipy.linalg import expm, expm_frechet

from ... import guide
from .. import spatial
from ..packet import bank
from . import collision as c, forecast, inference as f


@pytest.mark.parametrize("n", [8, 10])
def test_both_polarities_and_the_colour_clock(n):
    w = bank.profile(n)
    t = 2**n
    for j in (0, 1, -22, 96, 258, -320, 651):
        k = c.pitches(n, j)
        energy, tap = c.charged(n, np.array([k]), bank.SLOPE, 1.)
        for side in (-1, 1):
            # A vacancy with pitch k removes a filled mode with opposite pitch.
            v = np.kron(np.r_[w, side*w[::-1]]/np.sqrt(2), bank.PLUS)
            h = spatial.spatial(n, np.array([0., 0., side*k]), bank.SLOPE)
            eig, vec = np.linalg.eigh(side*h)
            band = (eig > 0) & (eig < 1/t)
            assert band.sum() == 2
            np.testing.assert_allclose(t*eig[band], energy.item(), atol=1e-12, rtol=0)
            assert abs(np.linalg.norm(vec[:, band].conj().T @ v)-tap.item()) < 2e-12

        # Independently apply the two actual alternating colour contacts.
        swap = np.array([[0, 1], [1, 0]])
        across = np.array([[0, -np.exp(-1j*k)], [-np.exp(1j*k), 0]])
        h1, h2 = [guide.RATE*(np.eye(2)-x) for x in (swap, across)]
        step = 1j*expm(-1j*h2) @ expm(-1j*h1)
        marked = c.neutral(n, k)
        assert abs(np.max(np.angle(np.linalg.eigvals(step)))*t/2-marked) < 1e-12
        if j:
            z = np.sin(c.HARMONICS*marked)
            assert abs(z @ f.FOURIER-marked) < 1e-10


def test_free_reversal_contact_cost_and_shift():
    s = c.Collision(8, 192)
    initial = s.initial
    a = s.travel(initial, c.DURATION)
    assert abs(np.vdot(a, a)-1) < 1e-12
    np.testing.assert_allclose(s.travel(a, -c.DURATION), initial, atol=2e-11, rtol=0)
    assert 0 < np.vdot(s.tap, s.tap) < 1
    for state in (a, s.travel(initial, 1448)):
        charges, mark = (abs(state)**2-abs(initial)**2) @ np.array([s.charge, s.mark]).T
        switch = s.gain*(abs(s.tap @ initial)**2-abs(s.tap @ state)**2)
        assert abs(charges+mark-switch) < 1e-12
    # Compare a shifted full matrix against the unshifted spectral solution.
    # A bias per stock cannot be read from one fixed-charge preparation.
    u = np.eye(len(a))*.09+s.generator()
    out = expm(-1j*7*u) @ initial
    np.testing.assert_allclose(out, np.exp(-.63j)*s.travel(initial, 7), atol=1e-12, rtol=0)


def test_energy_and_port_bounds_and_taylor_radius():
    for n in (8, 10):
        for pitch in c.PITCHES:
            p, q = c.aperture(pitch)
            assert np.max(c.neutral(n, c.pitches(n, q))) < .708
            k = c.pitches(n, p)
            drift = guide.RATE*2**n*(1-np.cos(k))**2/8
            assert np.max(drift) < f.BAND
            for strength in (.75, 1.):
                for v in (.75*bank.SLOPE, bank.SLOPE):
                    exact, overlap = c.charged(n, k, v, strength)
                    x = exact[p == 0].item()
                    predicted = np.hypot(x, 2**n*v*np.sin(k))
                    assert np.max(abs(exact-predicted)) < f.BAND
                    port = np.sqrt((1+x/predicted)/2)
                    assert np.max(abs(port-overlap)) < 3*f.BAND
    # Compare the divided differences to the independent matrix Frechet derivative.
    rng = np.random.default_rng(3289)
    for levels in ([1., 1., 1., 2.], [0., .3, .30000000001, .8]):
        u = np.linalg.qr(rng.normal(size=(4, 4)))[0]
        v = rng.normal(size=(4, 2)) @ np.array([1., 1j])
        v /= np.linalg.norm(v)
        h = (u*levels) @ u.T
        k = rng.normal(size=(4, 4))
        k = (k+k.T)/800
        b, db = expm_frechet(-3j*h, -3j*k)
        mask = np.array([1, 0, 1, 0])
        out = mask*(b @ v)
        grad = forecast.gradient(u, np.array(levels), v, out, 3.)
        slope = (grad*k).sum()
        assert abs(slope-2*np.vdot(out, db @ v).real) < 1e-12
        actual = np.linalg.norm(mask*(expm(-3j*(h+k)) @ v))**2
        assert abs(actual-np.linalg.norm(out)**2-slope) < 2*(3*np.linalg.norm(k, 2))**2


def test_fermion_mixer_by_explicit_occupation_minors():
    # Two momenta with two spin labels on each arm. Distinct outcomes include
    # every assignment of one output to each arm. The two inputs are mixed.
    p = np.array([.22, .31])
    splitter = np.kron(np.array([[1., 1.], [1., -1.]])/np.sqrt(2), np.eye(4))
    for turn in (0, 1):
        for sign in (-1, 1):
            value = 0.
            for i, j in np.ndindex(2, 2):
                pair = [2*i, 4+2*j+turn]
                columns = pair if sign > 0 else np.delete(np.arange(8), pair)
                for a, b in np.ndindex(4, 4):
                    exits = [a, b+4]
                    rows = exits if sign > 0 else np.delete(np.arange(8), exits)
                    value += p[i]*p[j]*abs(np.linalg.det(splitter[np.ix_(rows, columns)]))**2
            assert abs(value-.5*(p.sum()**2+(1-turn)*(p @ p))) < 1e-14
