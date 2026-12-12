"""Independent finite-packet tests, with no plane continuation at the boundaries."""

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import pulse_recoil as p


def lower_meter():
    t = np.diff(np.eye(p.N), axis=0)
    return t.T@t/2-np.diag(p.I % 2)/12-np.eye(p.N)


def test_delay_inversion_on_the_entire_bandwidth():
    u, v = p.clock_coefficients()
    a = np.linspace(-1.09, 1.09, 4097)
    t = np.outer(np.arange(1, p.ORDER+1), a)/3
    np.testing.assert_allclose(u@np.sin(t), a, rtol=0, atol=1e-8)
    np.testing.assert_allclose(v[0]+v[1:]@np.cos(t), a*a, rtol=0, atol=1e-8)


def test_full_flight_energy_and_endpoint_identity():
    g, b = lower_meter(), np.diag(p.END.astype(float))
    a = np.diag(np.ones(p.N-1), 1)
    x = -(a+a.T)/2
    z = g+b/2
    np.testing.assert_allclose(z@z+z/12, x@x, atol=1e-15, rtol=0)
    upper = np.diff(np.eye(p.N), axis=0)
    upper = upper.T@upper/2
    for r, contact in p.CASES:
        pulse, v = p.flight(r, contact)
        assert np.linalg.norm(np.diag(v)) == 0
        assert abs(np.linalg.norm(v)-1) < 1e-12
        h = p.arm.generator(contact)
        a, c = v.diagonal(1), v.diagonal(-1)
        joint = (np.vdot(v[p.arm.L, p.arm.U], h@v[p.arm.L, p.arm.U])).real
        gain = np.vdot(v, g@v).real
        loss = np.vdot(pulse, upper@pulse).real-np.vdot(v, v@upper).real
        cost = contact*np.linalg.norm(a-c)**2/2-np.sum(abs(a)**2+abs(c)**2)
        assert abs(gain-loss+cost) < 1e-12 and gain > 0 and cost < -.002
        assert abs(joint-1-np.vdot(pulse, upper@pulse)) < 1e-12
        assert abs(p.fourier(v)@(np.cos(p.P)**2)-np.linalg.norm(x@v)**2
                   -np.linalg.norm(b@v)**2/4) < 1e-12


def test_endpoint_order_and_two_quadratures():
    _, v = p.flight(.5, 1.)
    g, b = lower_meter(), np.diag(p.END.astype(float))
    delayed = p.quadratures(v)
    for k in range(1, p.ORDER+1):
        u = expm((-1j*k/3)*g)
        z = np.vdot(v, u@v)
        expected = [z.real, z.imag, np.vdot(b@v, u@v).imag, np.vdot(v, u@b@v).imag]
        np.testing.assert_allclose(delayed[:, k-1], expected, atol=1e-12)
    assert np.max(abs(delayed[2]-delayed[3])) > 1e-4


def test_without_a_gain_or_centre_calibration():
    rows = p.run()
    for row in rows:
        assert abs(row["balance"]) < row["balance_error"] < .00003
        assert row["band"][0] < 1/24 < row["band"][1] < row["pitch"][0]
        assert row["current"] > .35
    for data in (rows[:3], rows):
        result = p.free_scale(data)
        for key, value in (("gain", 1.), ("centre", -1/24), ("gap", 1/24)):
            assert result[key][0] < value < result[key][1]
    assert p.free_scale(rows[:3], pitch=True) is not None
    assert p.free_scale(rows, pitch=True) is None
    assert rows[-1]["gain"] > rows[2]["gain"]+.06


def test_no_input_and_corrupt_bins_fail_closed():
    _, v = p.flight(.5, 1., 0)
    assert np.all(v[p.arm.L[p.arm.U >= p.arm.L], p.arm.U[p.arm.U >= p.arm.L]] == 0)
    assert abs(np.vdot(v, lower_meter()@v)) < 1e-12
    data = p.panels(.5, 1., 103)
    data["hist"][0][0] += 1
    with pytest.raises(ValueError, match="Fourier"):
        p.recover(data, 1.)
