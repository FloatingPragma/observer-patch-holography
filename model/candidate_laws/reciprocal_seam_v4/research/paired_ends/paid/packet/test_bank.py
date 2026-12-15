"""Cross-check the reduced detector against the full occupied generator."""

from itertools import combinations

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import expm

from ... import guide
from .. import spatial
from . import bank as b, pointer, rotation


@pytest.mark.parametrize("side", [1, -1])
def test_full_generator_and_local_aperture(side):
    n, pitch = 8, 64
    t = 2**n
    length = t*b.SIZE
    source = b.bank(n, pitch)
    w = b.profile(n)
    initial = np.kron(np.r_[w, side*w[::-1]]/np.sqrt(2), b.PLUS)
    k = b.wave(n, pitch)
    h = np.array([spatial.spatial(n, v, b.SLOPE) for v in k])
    e, v = np.linalg.eigh(h)
    projected = (v.conj().transpose(0, 2, 1) @ initial)*(side*e > 0)*b.ENVELOPE[:, None]
    admit = np.linalg.norm(projected)**2
    assert abs(admit-source.admit) < 1e-12
    expected = side*t*np.sum(e*abs(projected)**2)/admit
    assert abs(source.mean(True)-expected) < 1e-11
    moved = np.einsum("kij,kj->ki", v, projected*np.exp(-1j*length*e))/np.sqrt(admit)
    # Construct the aperture in real space with an independent finite sum.
    x = np.arange(-length//8, length//8)+.5
    basis = np.exp(2j*np.pi*np.outer(x/length, b.BINS))/np.sqrt(length)
    shape = basis @ b.WINDOW
    overlaps = (shape.conj() @ basis)/np.linalg.norm(shape)
    cover = np.prod(overlaps[b.OFFSETS+4], axis=1)
    target = np.exp(1j*side*length*k[:, 2]/4)*cover
    np.testing.assert_allclose(cover, b.collector(n, pitch, False), atol=1e-13)
    for sign in (-1, 1):
        # A quarter phase between the two parities has the opposite
        # relative phase when expressed on the two original ends.
        tap = np.kron(np.r_[w, -1j*sign*w[::-1]]/np.sqrt(2), b.TAPS)
        expected = tap.conj() @ (target @ moved)
        actual = source.amplitudes(side, side/4, chirality=sign)
        np.testing.assert_allclose(abs(actual)**2, abs(expected)**2, atol=1e-10, rtol=0)


def test_pointer_characteristic_and_reduced_density():
    for s in b.HARMONICS/4:
        rate = quad(lambda x: np.cos(np.pi*x/2)**2*np.cos(s*x), -1, 1)[0]
        assert abs(rate-pointer.calibration(s)) < 1e-12
    for distance in (0., .02, .75, 1., 1.99, 2.):
        rate = quad(lambda x: np.cos(np.pi*x/2)*np.cos(np.pi*(x-distance)/2),
                    distance-1, 1)[0]
        assert abs(rate-pointer.coherence(distance, 1.)) < 1e-12
    # Trace the pointer by direct integration for a three-energy superposition.
    energies = np.array([.22, .37, .82])
    amp = np.array([.2j, .1-.4j, .3])
    kernel = pointer.coherence(energies[:, None]-energies[None, :], 1.)

    def rate(x):
        distance = x+energies
        wave = np.where(abs(distance) < 1, np.cos(np.pi*distance/2), 0.)
        return abs(amp @ wave)**2

    cuts = np.r_[-1-energies, 1-energies]
    assert abs(quad(rate, -2, 1, points=cuts)[0]-amp.conj() @ kernel @ amp) < 1e-12


@pytest.mark.parametrize("side", [1, -1])
def test_joint_counts_average_over_launches_before_discarding_the_stores(side):
    # Each launch separately populates either of two non-orthogonal modes.
    # The averaged density has rank two, unlike every individual contribution.
    def updates(a, c):
        return [np.outer(x, x.conj()) for x in np.array([a, c])]

    left = updates([.3, .2j], [.1j, .4])
    right = updates([.4j, -.1], [.25, -.25])
    actual = pointer.coincidences(np.mean(left, axis=0), np.mean(right, axis=0), side)
    for j, k in np.ndindex(2, 2):
        expected = np.mean([np.linalg.det(.5*np.eye(2)+side*(j*a+k*c))
                            for a in left for c in right])
        assert abs(actual[j, k]-expected) < 1e-14


def test_all_occupied_switch_outputs():
    # Build the two-particle rotation directly from its ordered occupation signs.
    basis = list(combinations(range(4), 2))
    for k in (*b.PITCHES, b.FLIGHT):
        s = b.bank(8, k)
        a, c = np.sqrt([s.admit, 1-s.admit])
        left, right = np.array([c, a, 0, 0]), np.array([0, 0, a, c])
        hop = np.outer(left, right)-np.outer(right, left)
        generator = np.zeros((6, 6))
        for col, word in enumerate(basis):
            for i, old in enumerate(word):
                stay = word[1-i]
                for new in range(4):
                    if new != stay:
                        pair = tuple(sorted((stay, new)))
                        generator[basis.index(pair), col] += (-1)**(i+pair.index(new))*hop[new, old]
        for angle in (0., guide.RATE, 2*guide.RATE):
            switch = expm(angle*generator)
            hits = switch[:, basis.index((0, 2))]**2
            np.testing.assert_allclose(hits, list(b.rotate(s.admit, angle).values()), atol=1e-14)
            np.testing.assert_allclose(switch.T @ switch, np.eye(6), atol=1e-14)
            # Shift each pair of store readings by the corresponding price
            # differences, then reverse. Every intermediate path telescopes.
            bills = s.bill(angle, field=guide.FIELD*256)
            energies = np.array([[x["left"], x["right"], x["field"]] for x in bills])
            for i, j in np.ndindex(6, 6):
                np.testing.assert_allclose((energies-energies[i])+(energies[j]-energies),
                                           np.tile(energies[j]-energies[i], (6, 1)), atol=1e-14)
            assert all(x["switch"] >= 0 for x in bills)
            assert abs(hits @ energies[:, 2]-guide.FIELD*256*(hits[0]+hits[-1])) < 1e-12


def test_half_turns_from_spatial_couplings():
    n = 8
    axes = rotation.axes(n)
    k = np.array([.07, .13, -.023])
    h = spatial.spatial(n, k, b.SLOPE)
    for i, spin in enumerate(axes):
        sign = 2*np.eye(3)[i]-1
        rotated = spatial.spatial(n, k*sign, b.SLOPE)
        u = np.kron(np.eye(2*n), spin)
        np.testing.assert_allclose(u @ h @ u.conj().T, rotated, atol=1e-14)
        assert np.linalg.norm(h-rotated) > .05
    for order in ((0, 1), (1, 2), (2, 0)):
        turns = axes[list(order)]*np.exp(1j*np.array([1.3, -.81]))[:, None, None]
        assert rotation.order(turns) == -1
    # Check the lifts without inserting the parity sign into the comparison.
    a, c = (np.kron(np.eye(2), x) for x in axes[:2])
    for count in (1, 2, 3):
        selections = list(combinations(range(4), count))
        first, second = [np.array([[np.linalg.det(u[np.ix_(f, g)]) for g in selections]
                                   for f in selections]) for u in (a, c)]
        np.testing.assert_allclose(first @ second, (-1)**count*second @ first, atol=1e-14)
    with pytest.raises(ValueError):
        rotation.order([axes[0], (axes[0]+axes[1])/np.sqrt(2)])
