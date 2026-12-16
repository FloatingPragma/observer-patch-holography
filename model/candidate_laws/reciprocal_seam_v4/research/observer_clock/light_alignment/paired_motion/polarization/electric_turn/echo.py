"""Return the filled orbitals while moving the extra charge through a scalar exit."""

import numpy as np

from .. import angular, motion
from . import calibration, pulse

I = np.eye(2)
N = 513
PHASE = np.exp(1j*np.pi/3)


def match(s):
    """Add an idle path to match the transfer to an odd count."""
    scale = np.sin(np.pi/(2*N))/s
    if not 0 < scale <= 1:
        raise ValueError("The chosen count cannot complete the transfer")
    return scale


def bound(reading, scale):
    endpoints = np.array([reading["low"], reading["high"]])
    miss = np.max(abs(np.cos(N*np.arcsin(endpoints*scale))))
    if miss > .001:
        raise ValueError("Check the matched pulse range")
    # pi/3 correction. Bound the operator error on the whole exterior algebra.
    column = 2*miss**2+miss**3
    return dict(miss=miss, amplitude=miss**3, lift=6*2*np.sqrt(2)*column)


def corrected(s):
    """Accepted amplitude with the final scalar phase removed."""
    a = calibration.amplify(s, N)
    d = PHASE-1
    return a*(1+2*d+d*d*a*a)/PHASE**2


def make(pulses, records, rng):
    """Only the charge comparisons set the real weights and clock exposures."""
    g, e = records["gram"], records["radius"]
    values, basis = np.linalg.eigh(g)
    eta = np.linalg.norm(e, 2)/values[0]
    if not 0 < eta < .001:
        raise ValueError("The response axes have not been calibrated")
    weights = (basis/np.sqrt(values)) @ basis.T
    weights /= np.linalg.norm(weights, 1, axis=1)[:, None]
    outputs, controls = [], []
    for row in weights:
        m = np.einsum("i,ijk->jk", row, pulses[:3])
        reading = calibration.observe(m, rng)
        scale = match(reading["value"])
        limits = bound(reading, scale)
        s = calibration.strength(m)
        if not reading["low"] <= s <= reading["high"]:
            raise ValueError("Missed pulse interval")
        z = corrected(s*scale)
        # Keep the actual residual phase. The omitted ports cost at most
        # the certified error against the fully populated implementation.
        outputs.append((z/abs(z))*m/s)
        controls.append(dict(weights=row, scale=scale, reading=reading, limits=limits))
    return outputs, dict(controls=controls, cosine=eta/(1-eta),
                         error=max(c["limits"]["lift"] for c in controls))


def mix(first, second):
    """Recombine two independently filtered additions on a balanced junction."""
    # The two tags at each input are an equal mixture. Count the two
    # outgoing charges without distinguishing the tags.
    packet = np.zeros((6, 4), complex)
    packet[[1, 2, 3, 4]] = np.kron(first, second)/2
    splitter = np.kron(np.array([[1., 1.], [1., -1.]])/np.sqrt(2), I)
    wave = angular.exterior(splitter, 2) @ packet
    end = np.sum(abs(wave)**2, axis=1)
    return np.array([end[0]+end[5], end[1:5].sum(), max(0., 1-end.sum())])


def sequence(maps):
    x, y, z = maps
    a, b = x.conj().T @ y, y.conj().T @ z

    def difference(u, v):
        return calibration.strength((u-v)/2)**2

    positive, negative = angular.filters(a)
    acceptance = calibration.strength(positive)**4
    return dict(once=difference(a, I), twice=difference(a @ a, I), other=difference(b @ b, I),
                four=difference(np.linalg.matrix_power(a, 4), I),
                order=difference(a @ b, b @ a),
                returned=calibration.strength(a)**2,
                label=np.array([acceptance/2, acceptance/2, 1-acceptance]),
                same=mix(positive, positive), opposite=mix(positive, negative))


def clock(h, source, turn, rng):
    """Split after the turn. Compare six free counts with parking in the store."""
    incoming = source @ turn
    outgoing = incoming
    for _ in range(6):
        outgoing = pulse.apply(h, outgoing)
    # Read just the uniform modes at one quadrature port. Misses stay in the denominator.
    accepted = source.conj().T @ (incoming+1j*outgoing)/2
    probability = calibration.strength(accepted)**2
    hits = int(motion.draw(rng, probability))
    # Two exchanges per turn. Widen by 1e-7 for imperfect transfer and roundoff.
    radius = motion.pad()+1e-7
    ends = hits/motion.COPIES+np.array([-radius, radius])
    if min(ends) <= .5 or max(ends) >= 1:
        raise ValueError("Check the signed branch of the storage clock")
    return dict(hits=hits, probability=probability, interval=np.arcsin(2*ends-1)/6)


def certify(counts, cost):
    """Constrain any two repeatable unitaries on the returned doublet."""
    failures = max(motion.COPIES-counts[k] for k in ("twice", "other", "order"))
    if failures < 0:
        raise ValueError("Check count range")
    # One-sided multiplicative Chernoff, plus eight occupied transfers.
    missed = max(2*failures, 8*np.log(1/motion.RISK))/motion.COPIES+8*cost
    defect = np.sqrt(8*missed)
    snap = defect/np.sqrt(2)
    projection = defect/2+2*snap
    if projection >= 1:
        raise ValueError("A scalar turn is still possible")
    return dict(failures=failures, miss=missed, defect=defect,
                first=snap, second=snap+np.sqrt(2)*projection)


def trial(pulses, records, rng, h, source):
    maps, controls = make(pulses, records, rng)
    rates = sequence(maps)
    counts = {k: (int(motion.draw(rng, v)) if np.isscalar(v)
                  else rng.multinomial(motion.COPIES, v)) for k, v in rates.items()}
    comparison = clock(h, source, maps[0].conj().T @ maps[1], rng)
    return dict(**controls, rates=rates, counts=counts, clock=comparison,
                certificate=certify(counts, controls["error"]))
