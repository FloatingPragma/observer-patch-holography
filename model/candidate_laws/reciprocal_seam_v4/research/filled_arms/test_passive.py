"""Independent spectral, work, boundary and occupied-input checks."""

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from . import passive as p
from .arms import Arms
from .independent import filter_tracks, histogram, launch, parallel, path


@pytest.mark.parametrize("first", (0, 1))
def test_recovery_work_and_blind_prediction(first):
    s = path(first)
    phases = np.linalg.eigvalsh(s.hamiltonian)
    u = expm(-1j*s.hamiltonian)
    data = p.banks(u)
    assert np.linalg.norm(p.reconstruct(data) - u*u[0, 0].conj()) < 2e-15
    rng = np.random.default_rng(411)
    for noise in (0, 1e-10):
        f, modes, error = p.read(data + rng.uniform(-noise, noise, data.shape))
        assert np.max(abs(f-phases+phases[0])) < 2*error
        fit = p.compare(f, error)
        assert fit["gain"][0] < RATE < fit["gain"][1]
        assert .02776 < fit["bulk"][0] < 1/36 < fit["bulk"][1] < .02779
        work = p.bills(s, modes[:, :7])
        for j, key in enumerate(("first", "paired"), 1):
            lo, hi = fit[key]
            assert lo < (work[j]-work[0]).sum() < hi
            assert lo < phases[4+j]-phases[4] < hi
        f[5] += 1e-5
        with pytest.raises(ValueError, match="centre"):
            p.compare(f, error)
    result = p.experiment(first)
    assert result["difference"] == pytest.approx((2*first-1)/36)
    assert result["promotion"] == pytest.approx([.485724216, .971202843])


def test_native_voltage_and_independent_many_body_calculation():
    s = path(1)
    reduced = Arms(ends=False)
    h = reduced.h.copy()
    # Enable the central contact in the reduced calculation.
    left, right, both = reduced.pairs[4]
    h[left, left] += RATE
    h[right, right] += RATE
    h[left, right] -= RATE
    h[right, left] -= RATE
    h[both, both] += 2*RATE
    levels = np.linalg.eigvalsh(h)
    work = np.sum(p.experiment(1)["prices"], axis=1)
    np.testing.assert_allclose(work[:2], levels[:2], rtol=0, atol=1e-13)
    assert np.min(abs(work[2]-levels)) < 1e-13
    # Compare one complex detector bank before reducing the five track loads.
    u = expm(-1j*s.hamiltonian)
    v = launch(filter_tracks(1)[0])
    signals, fixed = p.ports(7)
    signal = np.column_stack([signals[1], fixed.T])
    output = np.column_stack([p.ports(2)[0][3], p.ports(2)[1].T])
    op = np.linalg.qr(signal, mode="complete")[0]
    op = op[:, [5, 0, 6, 1, 7, 2, 8, 3, 9, 4]]
    read = np.linalg.qr(output, mode="complete")[0].conj().T
    load = histogram(parallel(read @ u @ op, v), 0)
    assert abs(load[1] - p.banks(u)[6, 8, 1]) < 2e-13
    assert sum(load[2:]) < 1e-25


def test_sublattice_width_bound():
    s = path(1)
    centre = s.electric.mean() + 2*RATE
    for j in (4, 5):
        parity = int(j == 4)
        edge = centre + (-1)**parity/72
        residual = s.hamiltonian-edge*np.eye(10)
        columns = residual[:, parity::2]
        bound = np.linalg.svd(columns, compute_uv=False)[-1]
        # Restriction to opposite parity also bounds the width about any centre.
        across = columns[1-parity::2, :]
        assert np.linalg.svd(across, compute_uv=False)[-1] == pytest.approx(
            2*RATE*np.sin(np.pi/22))
        assert bound == pytest.approx(p.narrowest(5, RATE))
        assert bound == pytest.approx(np.linalg.norm(residual @ p.signals()[:, j]))
    assert p.narrowest(176, RATE) > 1/72 > p.narrowest(177, RATE)


@pytest.mark.parametrize("n", (1, 2, 3, 5, 8))
def test_boundary_equation(n):
    for g, d in ((RATE, 1/72), (.3, -.25), (1., 0.)):
        grad = np.diff(np.eye(2*n), axis=0)
        h = g*grad.T @ grad + np.diag([d, -d]*n)
        expected = [g + sign*np.hypot(g, d) for sign in (-1, 1)]
        for k in range(1, n):
            gap = np.hypot(d, 2*g*np.cos(k*np.pi/(2*n)))
            expected.extend((2*g-gap, 2*g+gap))
        np.testing.assert_allclose(np.linalg.eigvalsh(h), sorted(expected), atol=4e-15, rtol=0)


def test_changes_that_preserve_and_break_the_inference():
    s = path(1)
    h = s.hamiltonian

    def infer(u):
        f, _, error = p.read(p.banks(u))
        return p.compare(f, error)

    for sign in (0., 1., -1.):
        result = infer(expm(-1j*(h + sign*5*np.eye(10))))
        assert result["bulk"][0] < 1/36 < result["bulk"][1]
    result = infer(expm(-1j*(h + 2*np.diag(s.electric))))
    assert result["bulk"][0] < 1/12 < result["bulk"][1]
    with pytest.raises(ValueError, match="intercept"):
        infer(expm(-1j*(h-np.diag(s.electric))))
    with pytest.raises(ValueError, match="exposure"):
        infer(expm(-.9j*h))
    with pytest.raises(ValueError, match="centre"):
        infer(expm(-1j*(h+np.diag(np.eye(10)[-1])/108)))
    with pytest.raises(ValueError, match="reciprocal"):
        infer(np.stack([s.evolve(2, v) for v in np.eye(10)]).T)
    with pytest.raises(ValueError, match="return"):
        p.read(np.ones((9, 37, 4))/2)
