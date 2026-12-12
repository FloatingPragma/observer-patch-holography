"""Infer a charge-transfer energy from simulated binary returns on the two contacts."""

import argparse
from fractions import Fraction
from functools import reduce
from hashlib import sha256
import json
from math import asin, factorial, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from . import conjugate, echo

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "counter.json"
H = 1/3
PERIODS = 2**16
FFT_SIZE = 4*PERIODS
TRIALS = 2**16
OTHER = .06


def input_fields():
    """Reconstruct the two terminal waves from the raw seam and face meters."""
    device = conjugate.Device()
    data = json.loads(conjugate.RECEIPT.read_bytes())
    np.testing.assert_array_equal(data["edges"], device.edges)
    c = np.array(device.c, dtype=float)
    lam, modes = np.linalg.eigh(c.T @ c)
    axis = c @ modes / np.sqrt(lam)
    theta = np.arccos(1-H**2*lam/2)
    omega = np.sin(theta)/H
    scale = np.sqrt(36*omega)
    waves = {}
    for row in data["repair"]:
        e = np.array([float(Fraction(t)) for t in row["electric_thirds"]])
        b = np.array([float(Fraction(t)) for t in row["face_means"]])
        z = (axis.T @ (e-H/2*c@b) + 1j*omega*(modes.T @ b)/np.sqrt(lam))/scale
        np.testing.assert_allclose(abs(z)**2 @ omega, float(Fraction(row["radiation"])),
                                   atol=1e-13)
        if row["matched"] in waves:
            np.testing.assert_allclose(waves[row["matched"]], z, atol=1e-14)
        waves[row["matched"]] = z
    contacts = [device.edges.index(edge)
                for edge in (conjugate.ACTIVE[:2], conjugate.ACTIVE[2:])]
    return theta, 3 * axis[contacts]/scale, waves[True], waves[False]


def finite_returns(gain, levels=6):
    """A second implementation with exponential Weyl matrices on a finite product."""
    theta, shifts, r, s = input_fields()
    down = np.diag(np.sqrt(np.arange(1, levels)), 1)
    translate = [reduce(np.kron, [expm(x*(down.T-down)) for x in z]) for z in shifts]
    n = np.arange(levels)
    cells = np.array(np.meshgrid(n, n, n, indexing="ij")).reshape(3, -1).T
    # Bits 00,01,10,11 index the position of each lower in its contact.
    h = np.diag(np.concatenate([cells @ theta/H + v + gain
                                for v in (67/144, 71/153, 71/153, 67/144)]))
    for i, t in enumerate(translate):
        move = np.array([[0, 0], [1, 0]])
        flip = np.kron(move, np.eye(2)) if i == 0 else np.kron(np.eye(2), move)
        step = np.kron(flip, t)
        h -= gain/2 * (step + step.T)
    values, states = eigh(h, driver="evd")
    ray = reduce(np.kron, [z**n / np.sqrt([float(factorial(i)) for i in n]) for z in r])
    ray /= np.linalg.norm(ray)
    probabilities = abs(ray @ states[2*len(ray):3*len(ray)])**2
    if not (.46 < values[0] < .49 and values[1] > .939
            and probabilities @ values**2 < 6.24 and np.vdot(s, s).real < .036):
        raise ValueError("The finite generator does not meet the scan bounds.")
    steps = np.arange(PERIODS)
    a = np.zeros(PERIODS, complex)
    for energy, p in zip(values, probabilities):
        if p > 1e-14:
            a += p * np.exp(-1j*H*energy*steps)
    b = np.exp(-1j*H*(313/306)*steps + (np.exp(-1j*np.outer(steps, theta))-1) @ abs(s)**2)
    return a, b


def acquire(a, b, seed, coherent=True):
    rng = np.random.default_rng(seed)
    delay = abs(np.diff(rng.integers(PERIODS, size=(TRIALS, 2)), axis=1)[:, 0])
    projections = []
    for phase in (1, -1, 1j, -1j):
        if coherent:
            chance = abs(a + phase*b)**2/4
        else:
            chance = (abs(a)**2+abs(b)**2)/4
        if np.max(chance) > 1+1e-10:
            raise ValueError("Invalid probabilities.")
        record = rng.random(TRIALS) < chance[delay]
        projections.append(np.bincount(delay, weights=record, minlength=PERIODS))
    return np.array(projections, dtype="<i4")


def read(counts):
    """Blind inversion. No energy arrays, trial vectors or nominal gain enter here."""
    x, y, u, v = counts
    grid = np.arange(int(FFT_SIZE*H/(2*pi))+1)
    observed = np.fft.fft((x-y) + 1j*(u-v), FFT_SIZE).real[grid] / TRIALS
    # Keep the unrestricted maximum. A stronger, resolved excited line can
    # give the wrong gap. The common spectral bound excludes those frequencies.
    unrestricted = int(observed.argmax())
    frequency_step = 2*pi / (H*FFT_SIZE)
    eligible = grid[grid * frequency_step >= 1/8]
    k = int(eligible[observed[eligible].argmax()])
    best = float(observed[k])
    frequency = k * frequency_step
    # Joint 99% bound over three scans and all tested frequencies.
    radius = sqrt(4 * log(600*len(grid)) / TRIALS)
    excess = best - radius - OTHER
    interval = None
    if excess > 1/PERIODS**2:
        width = 2*asin(1/(PERIODS*sqrt(excess))) / H
        interval = [max(0., frequency-width), min(1., frequency+width)]
    return dict(binary_returns=counts.sum(axis=1).tolist(),
                counts_sha256=sha256(counts.tobytes()).hexdigest(),
                grid_points=len(grid), simultaneous_error=radius,
                unrestricted_peak=unrestricted*frequency_step,
                unrestricted_maximum=float(observed[unrestricted]),
                selected_frequency=frequency, selected_maximum=best, interval=interval)


def run():
    a, b = finite_returns(1.)
    return dict(
        scope="Seeded binary detector on six oscillator levels per reference mode",
        delay_count=PERIODS, shots_per_phase=TRIALS,
        unit=read(acquire(a, b, 4949)), phase_erased=read(acquire(a, b, 4950, False)),
        half=read(acquire(*finite_returns(.5), 4951)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    else:
        echo.verify(result, json.loads(RECEIPT.read_bytes()))
