"""Drive, material transfer and electric readings on the two-plane apparatus."""

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import LinearOperator, cg

from .... import read
from ... import geometry, release
from .. import plane, ring
from . import two


def winding(phase=.5, stop=5):
    """Keep the signed sum, recording the layer as winding parity on a short path."""
    if stop < 2:
        raise ValueError("Both directions must be accessible")
    winding = np.arange(-stop, stop+1)
    forward = np.diag(np.ones(2*stop), -1)
    bias = np.kron(np.diag(plane.KAPPA*winding**2/4), np.eye(4))
    bias += np.kron(np.eye(len(winding)), plane.C*two.bands.BETA)
    hop = np.kron(forward, two.bands.HOP[3])
    origin = bias+hop+hop.conj().T
    driven = bias+np.exp(1j*phase)*hop+np.exp(-1j*phase)*hop.conj().T
    rotate = np.repeat(np.exp(1j*phase*winding), 4)
    residual = np.linalg.norm(driven-rotate[:, None]*origin*rotate.conj())
    # Send the same narrow packet through two consecutive unit intervals.
    packet = np.eye(len(origin))[:, 4*stop]
    middle = expm(-1j*origin) @ packet
    blank, pulse = (expm(-1j*h) @ middle for h in (origin, driven))
    return residual, abs(pulse[4*stop])**2-abs(blank[4*stop])**2


def measure(op):
    """Second derivative of a separated multiplet, including the reduced resolvent."""
    h, j, diamagnetic = (op.matrix(i) for i in range(3))
    energy, states = two.ground(op)
    rank = 1+abs(op.q)
    states = states[:, :rank]
    adj = states.conj().T
    current = j @ states
    first = adj @ current
    if np.linalg.norm(first) > 1e-8:
        raise ArithmeticError("Nonstationary input")
    current -= states @ first
    resolvent = LinearOperator(h.shape, dtype=complex, matvec=lambda v:
                              h @ v-energy[0]*v+states @ (adj @ v))
    response = adj @ (diamagnetic @ states)
    for i, v in enumerate(current.T):
        y, status = cg(resolvent, v, rtol=2e-11, atol=1e-13)
        if status or np.linalg.norm(resolvent @ y-v) > 1e-8:
            raise ArithmeticError("Check reduced solve")
        response[:, i] -= 2*(current.conj().T @ y)
    curvature = np.trace(response).real/rank
    if np.linalg.norm(response-curvature*np.eye(rank)) > 1e-7:
        raise ArithmeticError("Resolve the split lines")
    return energy[0], curvature, states


def port(q, other=False):
    if q not in (-1, 1):
        raise ValueError("Choose a transfer sign")
    index = 2*int((q < 0) ^ other)
    return ring.add(8, 4, index) if q > 0 else ring.add(8, 3, index).T


def transfer(neutral, charged, q, limit, other=False, route=0, divisor=1):
    """Uniform store. Route zero uses the gradient, ±1 use opposite depth paths."""
    if route not in (-1, 0, 1):
        raise ValueError("Unknown path")
    take = port(q, other)
    vector = (take @ neutral.reshape(-1, take.shape[1]).T).T
    allowed = np.linalg.norm(vector)**2
    if route:
        alpha = two.paths()[int(route < 0), 3]*np.sqrt(plane.KAPPA*two.modes()[1]/divisor)
        vector = two.shift(-q*route*alpha/2, limit) @ vector
    signal = np.linalg.norm(charged.conj().T @ vector.ravel())**2
    return dict(first=signal, higher=allowed-signal, blocked=1-allowed,
                outside=allowed-np.linalg.norm(vector)**2)


def compare(limit, divisor=1, active=(True, True)):
    neutral, ncurve, sample = measure(two.operator(0, limit, divisor, active))
    records = {}
    for q in (1, -1):
        charged, curve, target = measure(two.operator(q, limit, divisor, active))
        work = charged-neutral
        line = transfer(sample, target, q, limit)
        other = transfer(sample, target, q, limit, other=True)
        records[q] = dict(work=work, slope=work*divisor/plane.KAPPA,
                          product=work*(curve-ncurve), first=line["first"],
                          other=other["first"])
    if max(abs(x-y) for x, y in zip(*(r.values() for r in records.values()), strict=True)) > 1e-7:
        raise ArithmeticError("Check charge conjugation")
    return records[1]


def pulses():
    """Watch the same field displacement as a calibrated pulse on an empty path."""
    omega, eta = two.modes()
    power = two.paths()[0, 3]**2*eta
    work = power @ omega
    interference = power @ np.sin(omega)
    reports = {}
    for home in geometry.HOMES:
        rng, price, _ = release.calibrate(home, 55)
        # Compare a displaced vacuum with its free rotation and a second pulse.
        intervals = 9*price
        for sign in (1, -1):
            overlap = np.exp(plane.KAPPA*power @ (-1+sign*np.exp(-1j*omega)))
            hits = rng.binomial(read.TRIALS, (1+np.array([overlap.real, overlap.imag]))/2)
            angle, err, contrast = read.read(hits)
            reports[home, sign] = dict(work=intervals*work, angle=angle, error=err,
                                       prediction=np.sort(-sign*intervals*interference),
                                       contrast=contrast)
    return reports


def records(limit=2):
    neutral, _, sample = measure(two.operator(0, limit))
    reports = {}
    counters = {home: release.calibrate(home, 56) for home in geometry.HOMES}
    for q in (1, -1):
        energy, _, states = measure(two.operator(q, limit))
        for home, (rng, price, _) in counters.items():
            for route in (0, 1, -1):
                line = transfer(sample, states, q, limit, route=route)
                spill = max(0., line["outside"])
                probabilities = [line["first"], line["higher"]-spill, spill, line["blocked"]]
                hits = rng.multinomial(read.TRIALS, probabilities)/read.TRIALS
                reports[home, q, route] = dict(price=price*9, work=round(float(energy-neutral), 6),
                                               probability=hits, predicted=probabilities)
    return reports


if __name__ == "__main__":
    print(winding())
    for cutoff in (0, 1, 2, 3, 4):
        print(cutoff, compare(cutoff), flush=True)
    for scale in (16, 32):
        print(scale, compare(2, scale), flush=True)
    for family in ((False, False), (False, True), (True, False)):
        print(family, compare(2, active=family), flush=True)
    print(pulses())
    print(records())
