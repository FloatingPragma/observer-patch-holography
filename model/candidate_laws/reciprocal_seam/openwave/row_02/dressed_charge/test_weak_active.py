"""Audit the star spectrum without lifting the blank arrangements."""

from fractions import Fraction as F
from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_active as a


def site(gain, odd, match):
    delta = (5+sqrt(5)-sqrt(10))/2
    field = np.array([0, -.75, -.75 if match else -.25, .75])
    lap = np.array([[3, -1, -1, -1], [-1, 1, 0, 0], [-1, 0, 1, 0], [-1, 0, 0, 1]])
    return np.diag(field+delta+.5)+(-1 if odd else 1)*gain*lap/2


@pytest.mark.parametrize("gain", [.125, .5, 1., 1.37, 2.])
def test_every_visible_line_and_overlap(gain):
    for odd, match in [(True, False), (True, True), (False, False)]:
        e, r = np.linalg.eigh(site(gain, odd, match))
        _, base, _ = a.spectrum(0, gain, odd, match)
        _, values, prob = a.spectrum(1, gain, odd, match)
        np.testing.assert_allclose(values-base, e, atol=1e-12, rtol=0.)
        np.testing.assert_allclose(prob, r[1]**2, atol=1e-12, rtol=0.)
        if match:
            # The antisymmetric B,H vector occupies exactly the second price.
            assert abs(r[1, 1]+r[2, 1]) < 1e-12
            _, origin, _ = a.spectrum(0, gain, odd)
            _, actual, weights = a.spectrum(2, gain, odd)
            expected = [e[1]+e[i] for i in [0, 2, 3]]
            np.testing.assert_allclose(actual-origin, expected, atol=1e-12, rtol=0.)
            np.testing.assert_allclose(weights, 2*prob[[0, 2, 3]], atol=1e-12, rtol=0.)


def test_reflection_and_fourier_law():
    # Build the involution with the specified compression and iterate it.
    h, v = a.matrix(2, 1., True)
    e, columns = np.linalg.eigh(h)
    v /= np.linalg.norm(v)
    identity = np.eye(len(v))
    c = identity-2*h/a.WIDTH
    s = (columns*np.sqrt(1-(1-2*e/a.WIDTH)**2))@columns.T
    step = np.block([[c, s], [-s, c]])
    np.testing.assert_allclose(step.T@step, np.eye(len(step)), atol=1e-13)
    # A shorter clock makes direct amplitude evolution inexpensive.
    n = 256
    packet = np.fft.ifft(np.fft.fft(np.r_[np.ones(n//4), np.zeros(3*n//4)])**4).real
    packet /= np.linalg.norm(packet)
    u = np.r_[v, 0*v]
    bank = []
    for weight in packet:
        bank.append(u*weight)
        u = step@u
    direct = np.linalg.norm(np.fft.fft(bank, axis=0), axis=1)**2/n
    expected = np.zeros(n)
    _, prices, rates = a.spectrum(2, 1., True)
    for x, p in zip(prices, rates, strict=True):
        centre = np.arcsin(np.sqrt(x/a.WIDTH))*n/np.pi
        expected += p*(a.s.kernel(centre, n)+a.s.kernel(-centre, n))/2
    np.testing.assert_allclose(direct, expected, atol=2e-13)


def test_three_zero_crossings_by_rational_comparison():
    # Negativity of the Schur complement below all three leaves certifies
    # a line below zero. For two charges add the odd leaf price throughout.
    root5, root10 = 2236067977499, 3162277660168
    for x, square in [(root5, 5), (root10, 10)]:
        assert x*x < square*10**24 < (x+1)**2
    for match, pair, limit in [(False, False, 123047864),
                               (True, False, 119876778), (True, True, 168298077)]:
        for i in range(2):
            # Lower endpoint with smaller offset. Upper with larger offset.
            g = F(limit+i, 10**8)
            d = 3+F(root5-root10+2*i-1, 2*10**12)
            if pair:
                d += d-F(3, 4)-g/2
            leaves = [d-g/2-F(x, 4) for x in (3, 3 if match else 1, -3)]
            assert min(leaves) > 0
            pivot = d-3*g/2-g*g/4*sum(1/y for y in leaves)
            assert (1-2*i)*pivot > 0


def test_independent_scans_and_held_pair():
    result = a.run()
    for row in [*result["odd"], result["even"]]:
        odd = "joint" in row
        for key in ["single", "matched"] if odd else ["single"]:
            levels = np.linalg.eigvalsh(site(row["gain"], odd, key == "matched"))
            assert len(row[key]) == 4
            for (lo, hi), value in zip(row[key], levels, strict=True):
                assert lo < value < hi
        if odd:
            for (a0, a1), (b0, b1) in zip(row["predicted"], row["joint"], strict=True):
                assert a0 < b0 < b1 < a1
            assert 2*row["matched"][0][1] < row["joint"][0][0]
        for key in ["one", "blank", "reference", "calibration", "pair"] if odd else ["one", "blank"]:
            bank = row[key]
            assert bank["n"]+bank["failures"] == a.m.SHOTS
            assert all(line["floor"] > 0 for line in bank["lines"])
    assert result["odd"][-1]["single"][0][1] < 0
    assert result["even"]["single"][0][0] > 2
    with pytest.raises(ValueError, match="Incomplete"):
        a.read(np.zeros(a.N//2+1, dtype=int))
    with pytest.raises(ValueError, match="Check gain"):
        a.matrix(2, 1., True, True)
