"""An unshaped entrance, a physical loading delay and the full no-click ledger."""

import json
from math import asin, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import frame_escape as op

DELAYS = np.array([0]+[1 << j for j in range(16)])
TRIALS = 2**22
CASES = {"clock": (), "first": (0,), "other": (1,), "both": (0, 1)}
EPS = sqrt(2*log(2*len(CASES)*len(DELAYS)*2/.01)/TRIALS)
# Two quadratures, two arms and the certified 10^-18 bright amplitude per arm.
# This additional numerical allowance is checked against an independent formula.
ALLOWANCE = sqrt(2)*(EPS+1e-9)


def setting(k, site=0, gain=1):
    """Amplitude on the late sharp address, and surviving weight before the delay."""
    h = op.hamiltonian(k, gain)
    # Early load pays one extra c4 step before the common release. The final
    # step after the late swap acts on both branches and drops from the overlap.
    cue = np.exp(-1j*op.field(k)[site]/108)
    keep = expm(-2j*h)[:9, :9]
    state = np.r_[np.linalg.matrix_power(keep, op.CHECKS)[:, site], 0j]
    levels, modes = np.linalg.eigh(h)
    at = np.exp(-1j*np.outer(DELAYS, levels)/3) @ (modes[site]*(modes.T@state))
    return cue*at, float(np.vdot(state, state).real)


def clock():
    """Vacancy on the neutral 3972–3975 link. Read both position and current."""
    w, f = op.blank()
    if (w[3972], w[3975], f[3972, 3975]) != (4, 0, 0):
        raise ValueError("Missing neutral clock")
    h = np.array([[1., -1.], [-1., 1.]])/2
    a, b = np.array([expm(-1j*h*(int(n)/3))[:, 0] for n in DELAYS]).T
    return abs(a)**2-abs(b)**2-2j*(a.conj()*b).imag


def ledger(slots):
    """Joint plus, minus, first click. Read no charged location during the delay."""
    overlap, live = clock(), 1.
    if slots:
        overlap = np.ones(len(DELAYS), dtype=complex)
        for k in slots:
            a, p = setting(k)
            overlap *= a
            live *= p
    xy = np.column_stack((overlap.real, overlap.imag))
    failed = np.full_like(xy, (1-live)/2)
    result = np.stack(((1+live)/4+xy/2, (1+live)/4-xy/2, failed), axis=2)
    if np.min(result) < -1e-12:
        raise ArithmeticError("Unphysical probabilities")
    return np.maximum(result, 0.)


def frequency(counts):
    """Full-score inversion in the primary clock interval, allowing lost trials."""
    if (counts.shape != (len(DELAYS), 2, 3) or not np.issubdtype(counts.dtype, np.integer)
            or np.any(counts < 0) or not np.all(counts.sum(axis=-1) == TRIALS)):
        raise ValueError("Expected complete records")
    x, y = ((counts[..., 0]-counts[..., 1])/TRIALS).T
    z = x+1j*y
    if np.min(abs(z)) <= ALLOWANCE:
        raise ValueError("Unresolved overlap")
    radius = 2*asin(ALLOWANCE/np.min(abs(z)))
    if 3*radius >= pi:
        raise ValueError("Phase unwrap is not unique")
    old = 0.
    lo, hi = -pi, pi
    for n, value in zip(DELAYS[1:], -np.angle(z[1:]*z[0].conjugate()), strict=True):
        if n == 1 and abs(value)+radius >= pi:
            raise ValueError("One-step alias")
        new = value+2*pi*round((2*old-value)/(2*pi))
        lo, hi = max(lo, (new-radius)/n), min(hi, (new+radius)/n)
        if lo > hi:
            raise ValueError("No constant frequency fits all readings")
        old = new
    return float(lo), float(hi)


def readout():
    rng = np.random.default_rng(2026120114)
    samples = {key: rng.multinomial(TRIALS, ledger(slots)) for key, slots in CASES.items()}
    turns = {key: frequency(data) for key, data in samples.items()}
    tick = turns["clock"]
    if tick[0] <= 0:
        raise ArithmeticError("No positive time calibration")
    weights = {}
    for key in ("first", "other", "both"):
        values = [x/t for x in turns[key] for t in tick]
        weights[key] = (min(values), max(values))
    return dict(trials=TRIALS, seed=2026120114, tick=tick, energy=weights,
                prediction=[2*x for x in weights["first"]],
                delays=DELAYS.tolist(), records={k: v.tolist() for k, v in samples.items()})


if __name__ == "__main__":
    print(json.dumps(readout(), allow_nan=False))
