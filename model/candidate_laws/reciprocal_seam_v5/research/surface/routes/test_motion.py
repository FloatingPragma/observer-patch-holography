"""Check refusals, hidden coherence and the range of the longer move comparison."""

import numpy as np

from . import banks, chart, motion, wave


def test_all_moves_and_source_cones():
    result = motion.report()
    assert result["moves"] == 52590 and result["origins"] == 11498
    assert result["layers"] == (9, 62)
    legs, sites = result["example"]
    assert sites == [[-1, 2, 32], [0, 1, 32]]
    keys, links, _ = chart.screen_patch.read()
    for path in legs:
        i, j, k = np.searchsorted(keys, path)
        assert j in links[i] and k in links[j]
    np.testing.assert_allclose(result["sharp"], [.25, .0625, .6875], atol=1e-14, rtol=0)
    assert .6874 < result["blank"][2] < .6875
    assert .68749 < result["offset"][2] < .6875


def test_full_arrival_by_independent_link_product():
    for fields in ((0, 0), (-1, -2), (-2, -1), (3, -3)):
        for tag in (4, 5):
            p, q = (abs(banks.law.Sector([(0, 1)], {0: tag, 1: 0}, [f]).evolve(1)[1])**2
                    for f in fields)
            np.testing.assert_allclose(motion.leg(tag, fields), (1-p, p*(1-q), p*q),
                                       atol=1e-14, rtol=0)
        r, s, lost = motion.independent(fields)
        assert abs(r+s+lost-1) < 1e-14 and lost**2 > 4*r*s


def test_dressed_interchange_and_dephasing():
    for field, expected in (((-1, -2), 0), ((0, 0), 1), ((-3, -3), -1)):
        cost, result = motion.interferometer(field)
        assert abs(cost-expected) < 1e-14
        np.testing.assert_allclose(result, [(1, .5), (.5, .5), (0, .5)], atol=1e-14, rtol=0)
        gate, sector = motion.reverse_path(5, field)
        assert sector.fluxes[int(gate[:, 0].argmax())] == tuple(t+3 for t in field)
        np.testing.assert_array_equal(gate @ gate, np.eye(3))


def test_extended_wave_and_local_coverage():
    result = wave.check()
    assert result["old"] == (24, 24, 72, 48, 12, 12)
    assert result["corrected"] == (3840, 3840, 18432, 18432, 6144, 6144)
    assert result["sixth"] == 863232
    assert result["candidates"] == 8
    assert result["survey"] == (56458, 933, [12568, 57195, 6315, 6803], 42, 98, 0)
    gaps = np.array(result["gaps"])
    assert np.all(gaps > 0) and np.all(gaps[:-1] > 15*gaps[1:])


def test_weighted_tensors_using_all_indices_and_plane_waves():
    v, w = wave.stencil(wave.NEW)
    points = v*wave.SCALE
    eye = np.eye(3)
    second = np.einsum("ni,nj,n->ij", points, points, w)
    fourth = np.einsum("na,nb,nc,nd,n->abcd", points, points, points, points, w)
    isotropic = np.einsum("ij,kl->ijkl", eye, eye)
    target = isotropic+isotropic.transpose(0, 2, 1, 3)+isotropic.transpose(0, 3, 2, 1)
    np.testing.assert_allclose(second, 960*eye, rtol=0, atol=1e-11)
    np.testing.assert_allclose(fourth, 384*target, rtol=0, atol=1e-11)
    k = np.array([3, -5, 1])/8
    h = .25
    direct = sum(w*(1-np.exp(1j*h*(points @ k))))/h**2
    assert abs(direct-wave.phase(k, h)) < 1e-10
