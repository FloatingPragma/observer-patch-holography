"""Resolve alternating electric and exchange terms without a supplied energy centre."""

import json
from math import comb

import numpy as np
from sympy import Matrix, Rational as R

from . import pulse_recoil as pulse

N, SHOTS = pulse.N, pulse.SHOTS
LABELS = ("centre", "stagger", "exchange", "contrast")
METERS = ("ordinary", "reverse", "offset", "slow", "even", "odd", "local", "hidden")
EPS = R(1, 380000)
WEIGHTS = [R(6*(-1)**(k+1)*comb(12, 6-k), k*comb(12, 6)) for k in range(1, 7)]
ENERGY_ERROR = sum(map(abs, WEIGHTS))*EPS+R(1, 10**8)


def scores(v):
    """Even seat, odd swap on the even matching, odd swap on the odd matching."""
    def odd(start):
        j = np.arange(start, N-1, 2)
        return np.linalg.norm(v[j]-v[j+1])**2/2

    return [np.linalg.norm(v[::2])**2, odd(0), odd(1)]


def blind_shift(packets):
    """Choose one six-seat detector bias invisible to the five first moments."""
    a = np.array([np.sum(abs(v[29:35])**2, axis=1) for v in packets])
    shift = np.linalg.svd(a, full_matrices=True)[2][-1]
    shift /= 16*shift[np.argmax(abs(shift))]
    if max(abs(a@shift)) > 1e-12:
        raise ArithmeticError("Unresolved null direction")
    return np.pad(shift, (29, N-35))


def meter(name, squares, hidden):
    """A fresh post-flight dwell only. The incident and collision operations stay fixed."""
    if name not in METERS:
        raise ValueError("Unknown detector")
    g = (np.array(squares)-squares[0])/36
    if name == "reverse":
        g = g[::-1]
    if name == "offset":
        g += 1/32
    if name == "local":
        g[32] += 1/16
    if name == "hidden":
        g += hidden
    j = np.full(N-1, 31/32 if name == "slow" else 1.)
    if name in ("even", "odd"):
        j += (1 if name == "even" else -1)*(-1)**np.arange(N-1)/16
    delta = np.diff(np.eye(N), axis=0)
    return delta.T@(j[:, None]*delta)/2+np.diag(g-1)


def clock(h, packets):
    """Imaginary quadrature for the packets, sharp seats and symmetric pairs."""
    e, modes = np.linalg.eigh(h)
    if max(abs(e)) > 1.09:
        raise ValueError("Outside the six-delay bandwidth")
    phases = np.sin(-np.outer(e, np.arange(1, 7))/3)
    weights = [np.sum(abs(modes.T@v)**2, axis=1) for v in packets]
    pairs = (modes[:-1]+modes[1:])**2/2
    return np.vstack((weights, modes**2, pairs))@phases


def fit(records):
    """Solve with the first four packets only. Test the fifth with its actual scores."""
    a = np.asarray(records)
    if (a.shape != (5, 9) or a.dtype.kind not in "iu" or a.min() < 0 or a.max() > SHOTS):
        raise ValueError("Invalid packet counts")
    design, energy = [], []
    for row in a:
        even, first, second, *delay = [R(int(n), SHOTS) for n in row]
        design.append([1, 2*even-1, first+second-1, first-second])
        energy.append(-sum(w*(2*f-1) for w, f in zip(WEIGHTS, delay, strict=True)))
    a = Matrix(design[:4])
    if not a.det():
        raise ValueError("Dependent calibration packets")
    inv = a.inv()
    value = inv*Matrix(energy[:4])
    norms = inv.applyfunc(abs)*Matrix.ones(4, 1)
    margin = 1-EPS*sum(norms[1:])
    if margin <= 0:
        raise ValueError("Unresolved calibration")
    error = (ENERGY_ERROR+EPS*sum(map(abs, value[1:])))/margin
    radius = error*norms
    row = Matrix([design[-1]])
    held = (row*value)[0]
    allowance = (1+sum(map(abs, row*inv)))*error
    return dict(estimates=dict(zip(LABELS, map(float, value), strict=True)),
                radii=dict(zip(LABELS, map(float, radius), strict=True)),
                forecast=float(held), measured=float(energy[-1]),
                allowance=float(allowance), consistent=bool(abs(held-energy[-1]) <= allowance))


def local_check(records, squares):
    """Withhold every localized input. Infer each bond separately before charging for it."""
    data = np.asarray(records)
    if (data.shape != (2*N-1, 6) or data.dtype.kind not in "iu"
            or data.min() < 0 or data.max() > SHOTS):
        raise ValueError("Invalid local counts")
    costs = np.asarray(squares)
    if costs.shape != (N,) or costs.dtype.kind not in "iu":
        raise ValueError("Missing sharp electric readings")
    means = -(2*data/SHOTS-1)@np.asarray(WEIGHTS, dtype=float)
    sharp, pair = means[:N], means[N:]
    gains = sharp[:-1]+sharp[1:]-2*pair
    diag = sharp+1-np.convolve(gains, [.5, .5])
    excess = diag-(costs.astype(float)-float(costs[0]))/36
    return dict(gains=gains.tolist(), extra=excess.tolist(),
                gain_error=4*float(ENERGY_ERROR)+1e-10,
                extra_error=5*float(ENERGY_ERROR)+1e-10)


def run():
    packets = [pulse.flight(r, contact)[1] for r, contact in pulse.CASES]
    squares = pulse.arm.source.squares(False, True)
    if squares != squares[:2]*(N//2):
        raise ValueError("Non-alternating electric readings")
    hidden = blind_shift(packets)
    rng = np.random.default_rng(26615019)
    measured = rng.binomial(SHOTS, [scores(v) for v in packets])
    result = {}
    for name in METERS:
        h = meter(name, squares, hidden)
        readings = rng.binomial(SHOTS, (1+clock(h, packets))/2)
        records = np.hstack((measured, readings[:5])).tolist()
        local = readings[5:].tolist()
        result[name] = dict(counts=records, **fit(records),
                            local=dict(counts=local, **local_check(local, squares)))
    return dict(field=(squares[0]-squares[1])/72, hidden=hidden[29:35].tolist(),
                panels=result)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
