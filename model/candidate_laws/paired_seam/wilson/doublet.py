"""Check what the v6 three-fermion spectrum identifies before using it as a decoder."""

import json

import numpy as np

from ...reciprocal_seam_v5.spheres import PINS
from ...reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere


def source():
    """Frozen Level 2 combined-study settings, including the supplied unit shift."""
    t = build_wilson_dirac(load_sphere(2)).toarray()
    eigen, modes = np.linalg.eigh(t)
    keep = (eigen > 0) & (eigen < 8)
    positive = eigen[keep]
    if sum(positive-positive[0] < 1e-9) != 2 or positive[2]-positive[0] < .1:
        raise ValueError("Unresolved lowest doublet")
    return np.hypot(positive, 1.), modes[:, keep]


def records(energy, modes, times):
    """Both analyzer outputs before any Fourier or intensity normalization."""
    phase = np.exp(-1j*np.outer(energy, times))
    u, v = modes[::2], modes[1::2]
    first = modes[0].conj()[:, None]*phase
    second = modes[1].conj()[:, None]*phase
    a, b = u @ first, u @ second
    c, d = v @ first, v @ second
    x, y = u[:, :2].conj().T, v[:, :2].conj().T
    determinant = a*d - b*c
    # Keep both launch spins. A fixed sum of the two launch columns would
    # select a different apparatus under a rephasing of the home frame.
    return (np.vstack((x @ a+y @ c, x @ b+y @ d)),
            np.vstack((x @ (determinant*a)+y @ (determinant*c),
                       x @ (determinant*b)+y @ (determinant*d))))


def lines(energy, modes):
    """Expand the determinant before sampling. No continuum or normal coordinate."""
    u, v = modes[::2], modes[1::2]
    overlap = np.outer(modes[0], modes[1]).conj()
    pair = (u[:, :, None]*v[:, None, :]).reshape(len(u), -1)
    pair *= (overlap-overlap.T).ravel()
    weights = []
    for launch in modes[:2].conj():
        for i in range(2):
            analysis = u[:, i, None].conj()*u + v[:, i, None].conj()*v
            weights.append(((analysis*launch).T @ pair).ravel())
    sums = (energy[:, None, None]+energy[None, :, None]+energy[None, None, :]).ravel()
    return sums, np.stack(weights)


def replay(sums, weights, times):
    """Evaluate the finite line sum in bounded memory, even for long exposures."""
    return np.hstack([weights @ np.exp(-1j*np.outer(sums, times[i:i+4]))
                      for i in range(0, len(times), 4)])


def spectrum(rows, step):
    """Pool powers over both launch spins and analyzer outputs before normalizing."""
    n = rows.shape[-1]
    omega = 2*np.pi*np.fft.fftfreq(n, d=step)
    power = np.sum(abs(np.fft.ifft(rows*np.hanning(n), axis=-1))**2, axis=0)
    positive = power[omega > 0]
    if positive.sum() <= 0:
        raise ValueError("No spectral weight")
    return omega[omega > 0], positive/positive.sum()


def summarize(one, three, step, threshold):
    omega, p1 = spectrum(one, step)
    _, p3 = spectrum(three, step)
    w = (omega >= threshold) & (omega <= threshold+5.)
    cumulative = np.cumsum(p3[w])
    return {"samples": len(omega)*2+2, "one_bins": float(1/(p1 @ p1)),
            "three_bins": float(1/(p3 @ p3)), "ratio": float((p1 @ p1)/(p3 @ p3)),
            "cum_vs_k_squared": float(np.corrcoef(omega[w]**2, cumulative)[0, 1])}


def calculate():
    energy, modes = source()
    times = .02*np.arange(4096)
    one, three = records(energy, modes, times)
    original = one[:2]+one[2:]
    bright = original[:, 0]/np.linalg.norm(original[:, 0])
    dark = np.array([-bright[1].conjugate(), bright[0].conjugate()])
    sums, weights = lines(energy, modes)
    sample = np.array([0, 1, 23, 49, 127, 522, 1024, 2047, 3028, 4095])
    residual = replay(sums, weights, times[sample])-three[:, sample]
    return {
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "sha256": PINS["levels"]["2"]["archive"], "home": 0, "step": .02,
        "input_shift": 1., "kinetic_cut": 8., "kinetic_modes": len(energy),
        "ordered_triples": len(sums), "threshold": float(sums.min()),
        "dark_over_bright": float(np.linalg.norm(dark.conj() @ original)
                                  / np.linalg.norm(bright.conj() @ original)),
        "tested_indices": sample.tolist(), "max_line_residual": float(np.max(abs(residual))),
        "pooled": [summarize(one[:, :n], three[:, :n], .02, sums.min())
                   for n in (1024, 2048, 4096)],
    }


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, allow_nan=False))
