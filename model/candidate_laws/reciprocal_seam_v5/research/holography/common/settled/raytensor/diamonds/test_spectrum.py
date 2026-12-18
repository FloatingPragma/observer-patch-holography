"""Check the waiting instrument, thermal completion and clock mismatch separately."""

import json
from math import acosh, cos, cosh, exp, log, pi, sin, sinh, sqrt
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from .....seeded_replay import check_draws
from . import duration, spectrum as s


def data():
    return json.loads(s.OUTPUT.read_bytes())


def test_spectrum_replay():
    fresh = json.loads(s.render(s.experiment()))
    check_draws(data(), fresh, "a750d4a1f8eccd42a7fa09a3baf4611f37d2532ef42180c015077abad2043458")
    check_spectra(fresh)


def test_spectrum_collider():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT to repeat the return instrument")
    fresh = s.experiment(Path(root))
    check_draws(data(), fresh, "a750d4a1f8eccd42a7fa09a3baf4611f37d2532ef42180c015077abad2043458")
    check_spectra(fresh)


def distance(i, j):
    u, v = s.contacts.POINTS[[i, j]]
    b = sqrt((1-u@u)*(1-v@v))
    return acosh(max(1, (1-u@v)/b)), b


def filter_value(d, f):
    thermal = pi*f/sinh(pi*f) if f else 1
    return thermal * (sin(d*f)/(d*f) if d*f else 1)


def test_timing_and_waits():
    result = data()
    counts = np.asarray(result["counts"])
    for m, row in enumerate(counts):
        t = m*s.STEP
        assert abs(row[0]/s.N - exp(-t)) <= s.ERROR
        for col, pair in zip((1, 3, 4, 5, 6), s.PAIRS, strict=True):
            d, b = distance(*pair)
            hit = exp(-t)*b*(cosh(d)+cosh(t))/16
            assert abs(row[col]/s.N-hit) <= s.ERROR
    # In a literal episode the waiting cost is paid only on a quiet launch.
    a = result["literal"]
    t = 5*s.STEP
    assert sum(a["endings"]) == a["entered"]
    assert abs(a["entered"]/a["attempts"]-exp(-t)) < 0.02
    assert abs(a["trials"]/(16*a["attempts"]) - 1/(1+cosh(t))) < 0.02
    assert abs(a["endings"][2]/a["endings"][1] - exp(-2*t)) < 0.04


def test_spectra_and_held_pairs():
    check_spectra(data())


def check_spectra(record):
    response = s.transform(record)
    for col, pair in zip((0, 2, 3, 4, 5), s.PAIRS, strict=True):
        d, b = distance(*pair)
        for f in (0, 0.25, 0.5, 1, 2):
            # A separate integral uses the two readings of the angular distance.
            def integrand(t):
                return 2*cos(f*t)/(b*(cosh(t)+cosh(d)))

            value = quad(integrand, 0, 45, epsabs=1e-12, epsrel=1e-12)[0]
            norm = 2*d/(b*sinh(d)) if d else 2/b
            assert abs(value/norm - filter_value(d, f)) < 1e-11
            lo, _, hi = response(f)[col]
            assert lo < value/norm < hi

    assert response(2)[4, 2] < 0 < response(2)[5, 0]
    assert response(1)[1, 0] > response(1)[0, 2]
    with pytest.raises(ValueError):
        response(2.01)
    bad = data()
    bad["counts"][0][1] = 0
    with pytest.raises(ValueError):
        s.transform(bad)


def test_positive_spectral_matrix():
    # Normalize by the two self spectra. Dividing each cross spectrum by its own
    # zero mode instead can give a negative eigenvalue, even at small frequency.
    distances = np.array([[distance(i, j)[0] for i in range(6)] for j in range(6)])
    norms = np.ones_like(distances)
    np.divide(distances, np.sinh(distances), out=norms, where=distances != 0)
    z, w = np.polynomial.legendre.leggauss(64)
    angle = 2*pi*np.arange(128)/128
    r = np.sqrt(1-z*z)[:, None]
    sky = np.stack(np.broadcast_arrays(r*np.cos(angle), r*np.sin(angle), z[:, None]), axis=-1)
    u = s.contacts.POINTS
    factors = (1-sky @ u.T)/np.sqrt(1-(u*u).sum(axis=1))
    for f in (0, 0.1, 0.5, 1, 2, 4, 8):
        by_pair = np.vectorize(filter_value)(distances, f)
        wave = factors**(-1+1j*f)
        gram = np.einsum("abc,abd,a->cd", wave.conj(), wave, w)/(2*len(angle))
        np.testing.assert_allclose(gram*filter_value(0, f), by_pair*norms, rtol=0, atol=1e-12)
        assert np.min(np.linalg.eigvalsh(by_pair * norms)) >= -1e-13
        if f == 0.1:
            assert np.min(np.linalg.eigvalsh(by_pair)) < -2e-5


def test_instrument_comparison():
    response = s.transform(data())
    charge = json.loads(duration.OUTPUT.read_bytes())
    short = duration.read(charge)[-1]
    _, direct, reset = duration.including_delivery(charge)
    for gap, phase in zip(*s.source(), strict=True):
        frequency, period = s.infer(response, gap, phase)
        assert frequency[0] < log(2)/(2*pi) < frequency[2]
        assert 13.62 < period[0] < pi*pi/log(2) < period[2] < 14.88
        assert short < reset[0] < reset[1] < period[0] < period[2] < direct[0]
        # If both clocks timed the same endpoints, H,Y would require a much higher
        # source frequency. Monotonicity then already separates the two answers at 1.
        assert phase[0]/short > 1
        assert response(1)[0, 2] < 0.28 < 0.97 < s.midpoint(gap[2])
        for g in gap:
            avg = quad(lambda u: exp(-g*u), 0, 1)[0]
            assert abs(exp(-g/2)/avg - s.midpoint(g)) < 1e-13
