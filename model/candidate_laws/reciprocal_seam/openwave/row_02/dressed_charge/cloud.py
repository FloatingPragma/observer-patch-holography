"""Recoil of a rigid, neutral four-stock packet with all c4 radiative modes."""

import argparse
from dataclasses import dataclass
from math import exp, pi

import numpy as np
from scipy.linalg import block_diag, eigh

from ....electric import CHARGE_THIRDS, swap_term
from .band import C, H, TILTS, chart, line
from .release import displacement

SHIFTS = np.array([[0, 0], [1, 0], [0, 1]])
OFFSETS = np.array([[0, 0], [1, 0], [-1, 1], [0, -1]])
DURATIONS = 2**22
REPEATS = 1024
RESOLUTION = 4 * 2 * pi / (DURATIONS * H)
PAD = 1e-9  # numerical margin on a level, separate from the spectral bound


@dataclass
class Chart:
    size: int
    frequencies: np.ndarray
    translations: np.ndarray
    kicks: np.ndarray
    parked_energy: float


def source(size=12):
    """Translate the same four material labels along each of three bond directions."""
    if size < 4:
        raise ValueError("the cloud needs distinct neighbours")
    count = size**2
    grid = np.arange(count).reshape(size, size)
    incidence, boundary = chart(size, size, primitive=True)
    lam, modes = np.linalg.eigh((boundary.T @ boundary).toarray())
    if abs(lam[0]) > 1e-11 or lam[1] < 1e-10:
        raise ValueError("expected one constant face mode")
    lam, modes = lam[1:], modes[:, 1:]
    angles = 2 * np.arcsin(H * np.sqrt(lam) / 2)
    omega = np.sin(angles) / H
    stocks = (5, 1, 2, 3)
    slots = grid[tuple(OFFSETS.T)]
    before = np.zeros(2 * count)
    before[slots] = [CHARGE_THIRDS[s] for s in stocks]
    static = np.linalg.lstsq(incidence.toarray(), before, rcond=None)[0]
    np.testing.assert_allclose(incidence @ static, before, atol=1e-12)
    rotations, kicks = [], []
    for j, shift in enumerate(SHIFTS):
        kick = np.zeros(3 * count)
        after = np.zeros_like(before)
        targets = count + grid[tuple(((OFFSETS + shift) % size).T)]
        for stock, start, end in zip(stocks, slots, targets, strict=True):
            term = swap_term(stock, 0)
            kick[j * count + start] = term.flux
            after[start], after[end] = CHARGE_THIRDS[term.left], CHARGE_THIRDS[term.right]
        np.testing.assert_array_equal(incidence @ kick, after - before)
        np.testing.assert_array_equal(kick.reshape(3, count).sum(axis=1), 0)
        curl = modes.T @ (boundary.T @ kick)
        updated = static + kick - boundary @ (modes @ (curl / lam))
        np.testing.assert_allclose(boundary.T @ updated, 0, atol=1e-12)
        np.testing.assert_allclose(updated @ updated, static @ static, atol=1e-12, rtol=0)
        kicks.append(curl / np.sqrt(2 * 18 * lam * omega))
        # Express the translated field in the frame of the arriving cluster.
        index = np.roll(grid, -shift, axis=(0, 1)).ravel()
        rotations.append(block_diag(1.0, modes.T @ modes[index]))
    return Chart(size, angles / H, np.array(rotations), np.array(kicks), static @ static / 36)


def projected(src, k, gain):
    """PHP and PH(1-P)HP in one total translation sector, P through one photon."""
    if gain <= 0 or abs(np.exp(1j * k * src.size) - 1) > 1e-12:
        raise ValueError("need positive gain and a closing wave")
    phase = np.exp(-1j * (SHIFTS @ [2 * k, k]))
    size = src.size**2
    hop = np.zeros((size, size), complex)
    left = np.zeros_like(hop)
    right = np.zeros_like(hop)
    for a, r, z in zip(phase, src.translations, src.kicks, strict=True):
        hop += a * (r @ displacement(z, 1))
        for b, t, w in zip(phase, src.translations, src.kicks, strict=True):
            # L_i=R_i D(z_i). Multiply on the full field before compressing.
            rot = r.T @ t
            left += a.conjugate() * b * (displacement(rot[1:, 1:] @ w - z, 1) @ rot)
            right += a * b.conjugate() * (r @ displacement(z - w, 1) @ t.T)
    loss = block_diag(left - hop.conj().T @ hop, right - hop @ hop.conj().T)
    np.testing.assert_allclose(loss, loss.conj().T, atol=1e-12, rtol=0)
    diag = np.diag(np.r_[0.0, src.frequencies] + 1.5 * gain)
    off = -gain * hop / 2
    return np.block([[diag, off.conj().T], [off, diag]]), loss * (gain / 2) ** 2


def _lowest(matrix):
    return eigh(matrix, subset_by_index=(0, 1), eigvals_only=True)


def level(src, k, gain):
    """Ground bracket, separation and phase-counter visibility on the whole fiber."""
    a, b = projected(src, k, gain)
    floor = 2 * min(src.frequencies) - PAD
    upper = _lowest(a)[0] + PAD
    trial = a[0, 0].real - abs(a[0, src.size**2]) + PAD
    if not upper <= trial + PAD < floor:
        raise ValueError("vacuum trial overlaps the complementary floor")
    lower = _lowest(a - b / (floor - upper))[0] - PAD
    threshold = trial + (floor - trial) / 10
    second = _lowest(a - b / (floor - threshold))[1] - PAD
    if second <= threshold:
        raise ValueError("the low line is unresolved")
    weight = (threshold - trial) / (threshold - lower)
    # At most 1/6 of the ground line falls beyond four inverse-DFT bins.
    # Assign every other component, aliases included, to the wrong outcome.
    success = weight * 5 / 6
    if success <= 0.5 or upper + RESOLUTION >= pi / H:
        raise ValueError("the principal phase median is unresolved")
    return dict(
        energy=[float(lower), float(upper)],
        weight=float(weight),
        failure=exp(-2 * REPEATS * (success - 0.5) ** 2),
    )


def compare(work, cp, error):
    """Pairwise necessary intervals for a common squared conversion of cp."""
    factors = np.array([1 - error, 1 + error])
    kinetic = work * factors
    momentum = cp[:, None] * factors
    if (
        error < 0 or np.min(kinetic) <= 0
        or np.any(kinetic[1:, 0] <= kinetic[:-1, 1])
    ):
        raise ValueError("work readings must resolve ordered positive increments")
    ratio = momentum**2 / kinetic[:, ::-1]
    rise = ratio[1:] - ratio[:-1, ::-1]
    if np.any(rise[:, 1] <= 0):
        return None  # nonincreasing ratio contradicts the shell for every scale
    if np.any(rise[:, 0] <= 0):
        raise ValueError("inconclusive relative calibration")
    return (kinetic[1:] - kinetic[:-1, ::-1]) / rise[:, ::-1]


def light_meter(src):
    """Signed seam quadrature means for the same three translation phases."""
    _, boundary = chart(src.size, src.size, primitive=True)
    m, n = np.indices((src.size, src.size))
    profile = np.cos(np.outer(2 * m + n, TILTS))
    electric = boundary @ profile
    magnetic = np.zeros_like(profile)
    samples = []
    for _ in range(3):
        samples.append(electric[src.size**2].copy())
        magnetic -= H * (boundary.T @ electric)
        electric += H * (boundary @ magnetic)
    first, middle, last = samples
    turns = np.arccos((last + first) / (2 * middle))
    np.testing.assert_allclose(
        turns, [line(k)["photon_turn"] for k in TILTS], rtol=0, atol=1e-12
    )
    return turns / H


def report(src, gain=1.0):
    readings = [level(src, k, gain) for k in (0, *TILTS)]
    energies = np.array([r["energy"] for r in readings])
    work = energies[1:] - energies[0, ::-1]
    # Each line median may move by one radius. Allow another radius around
    # that report for its confidence interval, on both sides of the subtraction.
    finite = work + 4 * RESOLUTION * np.array([-1, 1])
    photon = light_meter(src)
    pitch = 2 * C * np.array(TILTS)
    scales = compare(finite, pitch, 0.001)
    if scales is None or scales[0, 0] <= scales[1, 1]:
        raise ValueError("pitch conversion unresolved")
    if compare(finite, photon, 0.001) is not None:
        raise ValueError("photon conversion unresolved")

    def rest(cp):
        return (cp[:, None] ** 2 / work[:, ::-1] - work[:, ::-1]) / 2

    return dict(
        work=work,
        photon=rest(photon),
        pitch=rest(pitch),
        pitch_scale_squared=scales,
        wider_pitch_test=compare(finite, pitch, 0.002),
        weight=min(r["weight"] for r in readings),
        joint_failure=sum(r["failure"] for r in readings),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    setup = source()
    print("Fixed longitudinal energy", setup.parked_energy)
    for j in (1.0, 0.5):
        print("Gain", j)
        for name, result in report(setup, j).items():
            print(name, result)
