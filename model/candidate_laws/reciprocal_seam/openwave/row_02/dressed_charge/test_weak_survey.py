"""Cross-check the detector with explicit clock amplitudes and independent word projections."""

from math import log, pi, sqrt

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_survey as s


def test_fourier_counter():
    n = 256
    one = np.ones(n//4)
    shape = np.convolve(np.convolve(one, one), np.convolve(one, one))
    amp = shape/np.linalg.norm(shape)
    for centre in (0., .5, -2.35, 91., 127.9):
        evolved = amp*np.exp(2j*pi*centre*np.arange(len(amp))/n)
        expected = abs(np.fft.fft(evolved, n))**2/n
        np.testing.assert_allclose(s.kernel(centre, n), expected, atol=1e-14)
        delta = (np.arange(n)-centre+n/2) % n-n/2
        outer = np.abs(delta) >= s.BUFFER
        assert np.max(expected[outer]) <= s.TAIL/(2*s.WINDOW+1)


def test_all_energies_retained():
    h, odd, quartet = s.chamber()
    assert abs(np.trace(odd)-88) < 1e-12
    for p in (odd, quartet):
        np.testing.assert_allclose(p, p.T, atol=1e-14)
        np.testing.assert_allclose(p@p, p, atol=1e-14)
        np.testing.assert_allclose(p@h, h@p, atol=1e-14)
    np.testing.assert_allclose(odd@quartet, quartet@odd, atol=1e-14)
    e, states, _ = s.lines()
    assert len(e) == 136
    assert np.linalg.norm(states.T@states-np.eye(660)) < 1e-10
    for flag in (False, True):
        _, v = s.source(flag)
        mass = s.measure(v)
        assert abs(mass.sum()-1) < 1e-12
        if flag:
            assert mass[:, 1].sum() < 1e-26
        for t in (1/8, 2.5):
            direct = expm_multiply(1j*t*h, v)
            np.testing.assert_allclose(np.vdot(v, direct), np.exp(1j*t*e)@mass.sum(axis=1),
                                       atol=1e-12)
        # Compare with the filtered result only after obtaining the entire spectrum.
        name = "prepared" if flag else "direct"
        a, retained, raw = s.z.launch(name)
        assert abs(a*(raw.conj()@raw)-s.source(flag)[0]) < 1e-14
        near = (e < 800/233)
        assert np.count_nonzero(mass[near, 0] > 1e-12) == 1
        np.testing.assert_allclose(mass[near, 0].sum(),
                                   np.linalg.norm(retained)**2/np.linalg.norm(raw)**2,
                                   rtol=1e-10, atol=0)


def test_blind_selection_and_copies():
    result = s.run()
    for key, gain in (("unit", 1.), ("half", .5)):
        direct, prepared = result["scans"][key]
        assert direct["centre"] == prepared["centre"]
        for scan in (direct, prepared):
            assert sum(scan["totals"])+scan["refused"] == s.TRIALS
            a, b = scan["energy"]
            assert a < gain*(5-sqrt(10)/2) < b < gain*800/233
        assert direct["window"][1] > 2*direct["window"][0]
        assert prepared["window"][1] == 0
        assert direct["angular_floor"] > .00021
        assert prepared["angular_floor"] > .124
    marked = result["marked"]
    n = marked["copies"]
    assert marked["maximum"]/n < 2*sqrt(log(128*s.N/.01)/(2*n))
    with pytest.raises(ValueError, match="No resolved"):
        s.peak(np.ones(s.N), s.N)
