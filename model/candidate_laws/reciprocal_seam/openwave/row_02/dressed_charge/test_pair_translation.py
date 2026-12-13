"""Cross-check the modular witness, finite commutator and complete count inverse."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import pair_translation as p


def test_exact_cyclicity_for_both_contacts():
    assert p.cyclic(1.)["final_norm"] == 726900
    assert p.cyclic(.5)["final_norm"] == 385215
    with pytest.raises(ValueError):
        p.cyclic(.75)


def test_integrates_oscillations_over_entire_fitted_band():
    k = np.arange(-p.ORDER, p.TICKS+p.ORDER+1)/3
    x = np.linspace(-4.25, 4.25, 4097)
    actual = np.exp(1j*np.outer(x, k))@p.W
    ref = 24*np.exp(12j*x)*np.sinc(12*x/np.pi)
    assert np.max(abs(actual-ref)) < 1e-8
    assert p.RADIUS < 6.1e-6


@pytest.mark.parametrize("contact", [1., .5])
def test_operator_balance_including_entangled_end_inputs(contact):
    arm = p.arm
    n = len(arm.L)
    h = arm.generator(contact)
    rng = np.random.default_rng(2659)
    z = rng.normal(size=(4, n, 2))@np.array([1., 1j])
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    for step in (1, 2):
        i = arm.INDEX[:-step, :-step].ravel()
        j = arm.INDEX[step:, step:].ravel()
        valid = i >= 0
        s = coo_matrix((np.ones(valid.sum()), (j[valid], i[valid])), shape=h.shape).tocsr()
        deriv = np.sum(z.conj()*(1j*(h@s-s@h)@z.T).T, axis=1)
        shift, edge, field = p.ports(z, step)
        np.testing.assert_allclose(deriv, edge+(step % 2)*field/12, atol=1e-15, rtol=0)
        # A separate two-label Fourier aperture with complete, correlated outcomes.
        a = np.zeros((len(z), arm.N, arm.N), dtype=complex)
        a[:, arm.L, arm.U] = z
        joint = abs(np.fft.fft2(a, s=(2*arm.N,)*2, axes=(1, 2), norm="ortho"))**2
        phase = np.exp(-1j*step*p.pulse.P)
        via_ports = np.sum(joint*np.outer(phase, phase), axis=(1, 2))
        np.testing.assert_allclose(shift, via_ports, atol=1e-15, rtol=0)


def test_recover_force_without_work_or_a_velocity_ruler():
    data = p.run()
    for i, row in enumerate(data):
        active = i < 5
        a, b = row["1"], row["2"]
        lo, hi = a["decrement"]
        assert lo < int(active)/12 < hi and hi-lo < .00007
        assert np.max(np.abs(b["remainder"])) < 2*p.EPS+p.RADIUS
        assert np.linalg.norm(b["change"]) > .01
        if active:
            assert np.linalg.norm(a["remainder"]) > .03
    # Deliberately erase end currents, then spoil just one quadrature.
    raw = np.array(data[2]["2"]["counts"])
    raw[:, 2:2+len(p.W)] = p.SHOTS//2
    with pytest.raises(ValueError, match="Unexplained"):
        p.read(raw, 2)
    raw = np.array(data[2]["1"]["counts"])
    raw[1, 1] = p.SHOTS//2
    with pytest.raises(ValueError, match="Incompatible"):
        p.read(raw, 1)
    with pytest.raises(ValueError, match="Invalid"):
        p.read(raw[:, :-1], 1)
