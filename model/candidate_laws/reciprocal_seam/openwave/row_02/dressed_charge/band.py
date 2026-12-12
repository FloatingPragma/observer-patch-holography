"""Compare two momentum calibrations of the ideal honeycomb exchange band."""

import argparse
from math import asin, cos, pi, sin, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from ....electric import CHARGE_THIRDS, swap_term

H = 1 / 3  # observer time unit tau = h times the number of records
C = sqrt(3 / 2)  # face pitch and action unit set to one
TILTS = (pi / 6, pi / 3, pi / 2)


def recoil(work, cp):
    """Rest parameter demanded by this work reading if cp shares its shell."""
    if work <= 0 or cp < 0:
        raise ValueError("the recoil inverse needs a positive increment and |cp|")
    return (cp**2 - work**2) / (2 * work)


def line(k, gain=1.0):
    """k is the translation phase for half a face pitch on the direct-axis stripe."""
    if gain <= 0 or not 0 < abs(k) < 2 * pi / 3:
        raise ValueError("requires positive gain and the interior of the lower band")
    x = 2 * sin(k / 2) ** 2
    work = gain * x
    theta = 2 * asin(H * sqrt(x * (3 - x)))
    return dict(
        work=work,
        photon_turn=theta,
        photon_recoil=recoil(work, theta / H),
        pitch_recoil=recoil(work, C * 2 * abs(k)),
    )


def chart(length, width, *, primitive=False):
    """Oriented hexagons in stripe coordinates (2m+n,m) or primitive (m,n)."""
    size = length * width
    grid = np.arange(size).reshape(length, width)
    a = grid.ravel()
    b = np.roll(grid, (-1, 0) if primitive else (-2, -1), axis=(0, 1)).ravel()
    c = np.roll(grid, -1, axis=1 if primitive else 0).ravel()
    source = np.tile(a, 3)
    target = np.concatenate((a, b, c)) + size
    edges = np.arange(3 * size)
    signs = np.repeat([1, -1], 3 * size)
    incidence = sparse.csr_matrix(
        (signs, (np.r_[source, target], np.tile(edges, 2))), shape=(2 * size, 3 * size)
    )
    face = np.r_[a + size, b, b + 2 * size, c + size, c, a + 2 * size]
    orientations = np.repeat([1, -1] * 3, size)
    boundary = sparse.csr_matrix(
        (orientations, (face, np.tile(a, 6))), shape=(3 * size, size)
    )
    if (incidence @ boundary).nnz or not np.all(boundary.power(2).sum(axis=0) == 6):
        raise ValueError("expected closed elementary hexagons")
    return incidence, boundary


def photon_hand(boundary, k, length, width):
    """Three signed quadrature means at the same seam on separate preparations."""
    magnetic = np.zeros(length * width)
    electric = boundary @ np.repeat(np.cos(k * np.arange(length)), width)
    readings = []
    for _ in range(3):
        readings.append(electric[length * width])
        magnetic -= H * (boundary.T @ electric)
        electric += H * (boundary @ magnetic)
    first, middle, last = readings
    if abs(middle) < 1e-10:
        raise ValueError("unresolved midpoint")
    return float(np.arccos((last + first) / (2 * middle)))


def packet(k, gain=1.0, length=144, width=3, support=31):
    """Propagate a finite packet on the two sublattices without a field coupling."""
    expected = line(k, gain)
    if abs(np.exp(1j * length * k) - 1) > 1e-12:
        raise ValueError("the reference wave must close on the stripe")
    if width < 3 or not 2 <= support <= length - 4:
        raise ValueError("insufficient room for the hexagons or packet")
    incidence, boundary = chart(length, width)
    ell = np.arange(length)
    start = (length - support) // 2
    shape = np.zeros(length)
    shape[start:start + support] = np.sin(pi * np.arange(1, support + 1) / (support + 1))

    def launch(profile):
        paired = np.stack([profile, np.roll(profile, 1)])
        return np.repeat(paired.ravel(), width) / (np.linalg.norm(paired) * sqrt(width))

    def energy(word):
        # Sum odd-exchange projector probabilities over the sharp bond banks.
        return gain * np.linalg.norm(incidence.T @ word) ** 2 / 2

    carrier = np.exp(1j * k * ell)
    work = energy(launch(carrier))
    angle = photon_hand(boundary, k, length, width)
    np.testing.assert_allclose(
        [work, angle], [expected["work"], expected["photon_turn"]], rtol=0, atol=1e-12
    )
    initial = launch(shape * carrier)
    work_packet = energy(initial) - energy(launch(shape))
    shift = np.roll(initial.reshape(2, length, width), -1, axis=1)
    phase_hand = np.vdot(initial, shift)
    # One exchange projector per undirected bond.
    generator = (gain / 2) * (incidence @ incidence.T)
    words = expm_multiply(-1j * H * generator, initial, start=0, stop=6, num=7)
    law = np.abs(words) ** 2
    np.testing.assert_allclose(law.sum(axis=1), 1, atol=1e-12, rtol=0)
    positions = np.repeat(np.r_[ell, ell - 1], width) / 2
    means = law @ positions
    overlap = cos(pi / (support + 1))
    speed = gain * overlap * sin(k) / 2
    np.testing.assert_allclose(phase_hand, overlap * np.exp(1j * k), atol=1e-12, rtol=0)
    np.testing.assert_allclose(work_packet, overlap * work, atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        means - means[0], H * np.arange(7) * speed, atol=1e-11, rtol=0
    )
    return dict(
        tilt=float(np.angle(phase_hand)),
        packet_increment=float(work_packet),
        packet_drift=float(means[-1] - means[0]),
        photon_recoil=recoil(work, angle / H),
        pitch_recoil=recoil(work, 2 * C * abs(k)),
    )


def compensators(length=144, width=3):
    """Compare single and synchronous kicks on a neutral preparation."""
    incidence, boundary = chart(length, width)
    size = length * width
    stocks = (5, 1, 2, 3)
    # One lower and three colours on A, displaced by 0, e1, e2-e1, -e2.
    offsets = [(0, 0), (2, 1), (-1, -1), (-1, 0)]
    sites = [(ell % length) * width + m % width for ell, m in offsets]
    before = np.zeros(2 * size)
    before[sites] = [CHARGE_THIRDS[s] for s in stocks]

    def curl_spectrum(number):
        kick = np.zeros(3 * size)
        after = before.copy()
        for i, stock in zip(sites[:number], stocks[:number], strict=True):
            term = swap_term(stock, 0)
            kick[i] = term.flux
            after[i], after[i + size] = CHARGE_THIRDS[term.left], CHARGE_THIRDS[term.right]
        np.testing.assert_array_equal(incidence @ kick, after - before)
        curl = (boundary.T @ kick).reshape(length, width)
        return np.fft.fft2(curl, norm="ortho")

    single, joint = curl_spectrum(1), curl_spectrum(4)
    k = (2 * pi * np.fft.fftfreq(length))[:, None]
    r = (2 * pi * np.fft.fftfreq(width))[None, :]
    ratio = abs(1 - (np.exp(-1j*(2*k+r)) + np.exp(1j*(k+r)) + np.exp(1j*k)) / 3)**2
    np.testing.assert_allclose(abs(joint)**2, ratio * abs(single)**2, rtol=0, atol=1e-13)
    lam = 6 - 2 * (np.cos(2*k+r) + np.cos(k) + np.cos(k+r))
    radiative = lam > 1e-12
    theta = 2 * np.arcsin(H * np.sqrt(lam[radiative]) / 2)
    omega = np.sin(theta) / H

    def vacuum(curl):
        q = abs(curl[radiative])**2 / (2 * 18 * lam[radiative] * omega)
        return float(np.exp(-q.sum()))

    return vacuum(single), vacuum(joint), ratio


def report(gain=1.0):
    rows = [packet(k, gain) for k in TILTS]
    photon = np.array([r["photon_recoil"] for r in rows])
    pitch = np.array([r["pitch_recoil"] for r in rows])
    if not np.all(np.diff(photon) < 0) or not np.all(photon < 6 / gain):
        raise ValueError("unexpected common-wave recoil ordering")
    if gain <= sqrt(2) and (not np.all(np.diff(pitch) > 0) or pitch[0] <= 6 / gain):
        raise ValueError("unexpected pitch recoil ordering")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    for j in (1.0, 0.5):
        print(f"Gain {j:g}, common limit {6 / j:g}")
        print("tilt   packet work   packet drift   photon recoil   pitch recoil")
        for result in report(j):
            print("  ".join(f"{value:.8f}" for value in result.values()))
    single, joint, ratios = compensators()
    print(f"Radiative vacuum probability, parked {single:.8f}, moving {joint:.8f}")
    print("Joint / single mode weights", ratios[[12, 24, 36], 0])
