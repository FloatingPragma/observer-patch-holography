"""Three-delay calibration on the isolated sums and along one varying bridge."""

import numpy as np
from scipy.linalg import expm, schur

from . import joined_action as a
from . import test_joined_delays as d

TAU = 2 * np.pi


def family(key):
    s, half, v, _ = a.j.setup()
    _, e, _, _, b = a.j.controls(s, half, v)
    _, basis, h = next(x for x in a.sectors(s) if x[0] == key)
    off = basis.T @ s._generator(()) @ basis
    exchange = h[2] - off
    assert abs(np.linalg.norm(exchange, 2) - np.pi / 2) < 1e-12
    first = expm(-1j * h[0])
    mid = expm(-1j * h[1]) @ first

    def sample(r):
        u = expm(-1j * (off + r * exchange)) @ mid
        t, x = schur(u, output="complex")
        q = -np.angle(t.diagonal()) % TAU
        z = np.exp(-1j * q)
        eye = np.eye(len(x))
        assert np.linalg.norm(u @ x - x * z) < 1e-12
        assert np.linalg.norm(x.conj().T @ x - eye) < 1e-12
        gaps = np.min(abs(z[:, None] - z) + 2 * eye, axis=1)
        history = np.stack([x, first @ x, mid @ x])
        ramp = q + TAU * np.arange(3)[:, None]
        phase = np.exp(1j * np.arange(3)[:, None, None] * ramp / 3)
        ports = np.einsum("tki,tji->kji", phase, history) / 3
        rates = np.sum(abs(ports) ** 2, axis=1)
        return q, x, gaps, rates

    return sample, basis, v @ np.kron(b, b), e


def test_sector_one():
    sample, basis, products, e = family(1)
    y = products[:, -1]
    assert np.linalg.norm(y - basis @ (basis.T @ y)) < 1e-11
    r = 0.0
    prev = 2 * e[5] - TAU
    for _ in range(2000):
        q, x, gaps, ports = sample(r)
        gap = min(gaps) - 2e-9
        margin = np.min(np.diff(np.sort(ports, axis=0), axis=0)[-1]) - 1e-4
        assert gap > 0.011 and margin > 0.0188
        levels = q + TAU * ports.argmax(0)
        theta = prev + np.angle(np.exp(1j * (q - prev)))
        i = np.argmin(abs(theta - prev))
        prev = theta[i]
        assert abs(levels[i] - prev - TAU) < 1e-10
        if r == 0:
            assert 0.41 < min(levels) and max(levels) < 6.87
            assert abs(np.vdot(y, basis @ x[:, i])) > 1 - 1e-11
            assert abs(levels[i] - 2 * e[5]) < 1e-11
            np.testing.assert_allclose(
                ports[:, i], [0.12291, 0.44804, 0.42904], atol=6e-6, rtol=0
            )
        if r == 1:
            assert abs(prev - 1.26807056) < 1e-8
            np.testing.assert_allclose(
                ports[:, i], [0.11367, 0.64231, 0.24402], atol=6e-6, rtol=0
            )
            break
        r = min(1, r + min(gap / TAU, 0.99 * margin / (2 * (np.pi / gap + 0.7))))
    else:
        raise AssertionError("Incomplete interval")


def test_all_sums_and_obstruction():
    # All 19 groups, including every coherent superposition of repeated sums.
    d.test_isolated()
    sample, basis, products, e = family(5)
    antisymmetric = (products[:, 6 * 4 + 5] - products[:, 6 * 5 + 4]) / np.sqrt(2)
    assert np.linalg.norm(antisymmetric - basis @ (basis.T @ antisymmetric)) < 1e-11
    r = 0.0
    prev = e[4] + e[5]
    for _ in range(100):
        q, x, gaps, ports = sample(r)
        theta = prev + np.angle(np.exp(1j * (q - prev)))
        i = np.argmin(abs(theta - prev))
        prev = theta[i]
        gap = gaps[i] - 2e-9
        assert gap > 0.00025
        if r == 0:
            assert abs(np.vdot(antisymmetric, basis @ x[:, i])) > 1 - 1e-11
            assert abs(prev - 5.99231286) < 1e-8
            np.testing.assert_allclose(
                ports[:, i], [0.49072, 0.29148, 0.21781], atol=6e-6, rtol=0
            )
        if r == 1:
            assert abs(prev - 6.97669621) < 1e-8
            assert abs(q[i] - prev + TAU) < 1e-11
            np.testing.assert_allclose(
                ports[:, i], [0.93190, 0.03429, 0.03382], atol=6e-6, rtol=0
            )
            break
        r = min(1, r + gap / 4)
    else:
        raise AssertionError("Incomplete line")
