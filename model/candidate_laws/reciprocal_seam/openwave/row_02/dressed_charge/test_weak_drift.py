"""Cross-check terminal counts with a differentiated unfiltered launch."""

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_drift as d

f = d.f


def inside(x, band):
    lo, hi = np.array(band).T
    return np.all((lo <= x) & (x <= hi))


def velocity(h, y, v):
    return 1j*(h@(y*v)-y*(h@v))


def test_both_currents_and_signed_predictions():
    # Four unphased columns, never using a terminal half exchange or the sine inversion.
    h = f.generator()
    v = d.incident()
    cols = v[:, None]*(f.SINGLES[:, None] == np.arange(4))
    t0 = 0
    for t, row in d.run()['current'].items():
        if t != t0:
            cols = expm_multiply(-1j*(t-t0)*h, cols)
        t0 = t
        assert d.infer(row["counts"])['response'] == row['response']
        for j, y in enumerate((f.CENTRE, f.NEGATIVE)):
            m = cols.conj().T@velocity(h, y[:, None], cols)
            b = np.array([-2*np.trace(m, offset=k).imag for k in (1, 2, 3)])
            assert inside(b, np.array(row["harmonics"])[:, j])
            tangent = cols@(1j*np.arange(4)/3)
            slope = 2*np.vdot(tangent, velocity(h, y, cols.sum(axis=1))).real
            assert inside(slope, row['response'][j])
            test = b@np.sin(np.arange(1, 4)*np.pi/6)
            assert inside(test, row['held_out'][j]) and inside(test, row['predicted'][j])
            if t == 0 and j == 0:
                assert inside(slope, d.run()['bridge']['curvature'])
    direct = d.run()['current']
    assert np.min(direct[0]['response']) > 0 and np.max(direct[1]['response']) < 0
    assert direct[8]['response'][0][0] > 0 > direct[8]['response'][1][1]
    assert direct[4]['harmonics'][2][0][1] < 0 < direct[4]['harmonics'][2][1][0]


def test_half_gain_same_clock_and_contacts():
    # Halve every free rate after the kick. At 2 compare with the ordinary delay of 1.
    v = d.incident()
    h = f.generator()/2
    z, dz = expm_multiply(-2j*h, np.column_stack((v, 1j*f.CENTRE*v))).T
    for j, y in enumerate((f.CENTRE, f.NEGATIVE)):
        observed = 2*np.vdot(dz, velocity(h, y, z)).real
        assert inside(observed, np.array(d.run()['current'][1]['response'][j])/2)
        assert not inside(observed, d.run()['current'][2]['response'][j])


def test_spectator_work_and_contact_echo():
    # Resolve each possible pair of loads before and after the signed swap.
    v = d.incident()
    both = (d.MOUTH == 0) & (d.MOUTH[d.SWAP] == 0)
    price = d.run()['total_load']
    for k in [0., .376, -1.12, np.pi]:
        n = np.arange(3)
        assert np.allclose(np.exp(-1j*k*(n-1)**2), np.exp(-1j*k)*np.exp(1j*k*(n == 1)))
        assert np.allclose(np.exp(.5j*k*(n*n-(n-1)**2)), np.exp(1j*k*(n-.5)))
        p = 0.
        for left in range(3):
            for right in range(3):
                mask = ((d.MOUTH != 0) == (right == 1)) & ((d.MOUTH[d.SWAP] != 0) == (left == 1))
                # Explicit multiplicity of the spectator configurations on the other mouths.
                fixed = (left != 1)+(right != 1)
                mass = f.comb(27-fixed, 9-(left == 2)-(right == 2))/f.comb(27, 9)
                p += mass*np.linalg.norm(v[mask]-np.exp(1j*k*(left-right))*v[d.SWAP[mask]])**2/4
        assert abs(p-d.raw_odd(k)) < 2e-12
    x = f.CENTRE
    immediate = 2*np.vdot(1j*x*v, velocity(f.generator(), x, v)).real
    raw = 9*immediate + (12/13)*np.linalg.norm(v[both])**2
    assert inside(raw, price['prepared']['curvature'])
    assert inside(80/87, price['blank']['curvature'])
    assert inside(raw-80/87, price['excess']) and price['excess'][1] < -.1327


def test_incomplete_banks_and_bad_rates():
    with pytest.raises(ValueError):
        d.infer([[[1, 2, 3], [3, 2, 1]]]*6)
    for row in ([0, 0, 0], [1, -1, 2], [1., 1., 1.], [1, 2], [1, 0, d.BATCHES*f.TRIALS]):
        with pytest.raises(ValueError):
            d.analyse([[1, 1, 1], row])
    with pytest.raises(ValueError):
        d.detector(np.random.default_rng(42), 2*d.incident(), .5)
