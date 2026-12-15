"""Conditional geometric readings of the same measured six-holder wave action."""

import json
from pathlib import Path

import numpy as np
import pytest

G = 1 / np.sqrt(2)
V = 2 * (1 - G)
EDGE = np.diff(np.eye(6), axis=0)
D = EDGE.T @ EDGE
H = V * np.eye(6) + G * D
PARITY = np.array([1, -1] * 3)


def geometry(eps, alternate=1.0):
    # Fixed mass squared V. Normalize only the total tube volume.
    r = np.array([1, 1, 1 + eps, 1 + eps, 1, 1])
    lapse = np.sqrt(1 + (G / V) * (D @ r) / r)
    r *= np.sqrt(6 / np.sum(lapse * r**2))
    area = np.sqrt(G) * r**2 * alternate ** (PARITY / 2)
    length = lapse * r**2 / area
    return r, lapse, area, length


def coefficients(lapse, area, length):
    kinetic = area * length / lapse
    spring = area * lapse / length
    edge = np.sqrt(spring[:-1] * spring[1:])
    mass = V * area * lapse * length
    return kinetic, edge, np.diag(mass) + EDGE.T @ np.diag(edge) @ EDGE


def recover(lapse, volume):
    # Unknown mass. Feed in the independent lapse and volume only.
    eigen, basis = np.linalg.eigh(H / np.outer(lapse, lapse))
    assert 0 < eigen[0] < eigen[1]
    r = basis[:, 0] / lapse
    r *= np.sign(r[0])
    assert min(r) > 0
    r *= np.sqrt(volume / np.sum(lapse * r**2))
    return eigen[0], r, np.sqrt(G) * r**2


@pytest.mark.parametrize(
    "eps,target", [(0.0, 1.0), (0.1, 0.933890704692), (-0.1, 1.066719161284)]
)
def test_fixed_volume_and_wave_records(eps, target):
    r, lapse, area, length = geometry(eps)
    np.testing.assert_allclose(area / area[::-1], 1, atol=1e-14, rtol=0)
    assert abs(area[0] / np.sqrt(G) - target) < 1e-11
    assert abs(area @ length - 6) < 1e-13
    assert lapse[0] == lapse[-1] == 1 and np.max(abs(lapse - 1)) < 0.1
    np.testing.assert_allclose(length / lapse, 1 / np.sqrt(G), rtol=0, atol=1e-14)
    k, edge, h = coefficients(lapse, area, length)
    np.testing.assert_allclose(k, r**2, rtol=0, atol=1e-14)
    np.testing.assert_allclose(h, H * np.outer(r, r), rtol=0, atol=1e-14)
    # Three-term recurrence, every recorded release, no fitted interior data.
    data = json.loads(Path(__file__).with_name("pair_ruler.json").read_bytes())
    assert data["chart"]["holders"] == [288, 291, 290, 481, 483, 480]
    assert (
        data["chart"]["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
    )
    u = (np.array(data["impulse_real"]) + 1j * np.array(data["impulse_imag"])) / data[
        "amplitude_denominator"
    ]
    z = u * np.exp(-1j * np.pi * np.arange(len(u)) / 4)[:, None, None]
    phi = z[:2] / r[:, None]
    for target_z in z[2:]:
        nxt = 2 * phi[1] - phi[0] - (h @ phi[1]) / k[:, None]
        np.testing.assert_allclose(r[:, None] * nxt, target_z, rtol=0, atol=2e-14)
        phi = np.stack((phi[1], nxt))
    # Both products entering the Wronskian current are unchanged.
    np.testing.assert_allclose(edge / (r[1:] * r[:-1]), G, rtol=0, atol=1e-14)
    mu2, found, answer = recover(lapse, 6)
    assert abs(mu2 - V) < 1e-14
    np.testing.assert_allclose(found, r, atol=1e-13, rtol=0)
    np.testing.assert_allclose(answer, area, atol=1e-13, rtol=0)


def test_alternating_freedom_and_clock_scale():
    r, lapse, area, length = geometry(0.1)
    other = geometry(0.1, 1.44)
    assert abs(other[2] @ other[3] - 6) < 1e-13
    for a, b in zip(
        coefficients(lapse, area, length), coefficients(*other[1:]), strict=True
    ):
        np.testing.assert_allclose(a, b, atol=1e-14, rtol=0)
    assert abs(other[2][0] / area[0] - 1.2) < 1e-14
    assert abs(other[2][0] / other[2][-1] - 1.44) < 1e-14
    mu2, found, answer = recover(2 * lapse, 6)
    assert abs(mu2 - V / 4) < 1e-14
    np.testing.assert_allclose(found, r / np.sqrt(2), atol=1e-13, rtol=0)
    np.testing.assert_allclose(answer, area / 2, atol=1e-13, rtol=0)
