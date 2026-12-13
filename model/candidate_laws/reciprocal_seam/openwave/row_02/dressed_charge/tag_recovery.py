"""Recover a transported label using two conjugate quadratures and test its relative phase."""

import json
from math import log, pi, sqrt

import numpy as np
from scipy.special import betaincinv, ndtr

from . import label_clock as clock

reg = clock.reg
SHOTS = 2**26
SEED = reg.SEED+3
EDGES = np.linspace(-6., 6., 97)
CENTRES = np.r_[EDGES[0], (EDGES[1:]+EDGES[:-1])/2, EDGES[-1]]
WEIGHTS = np.diff(np.r_[0., ndtr(EDGES), 1.])
CASES = ("passive", "feedback", "twice_ground", "position_copy", "label_plate")
WAITS = (4, 36)
PANELS = len(CASES)*len(WAITS)*2
SCORES = 6+PANELS*2*4
EPS = sqrt(log(2*SCORES/.009)/(2*SHOTS)) + 1e-10


def binned_phase(q):
    """E exp(i q(X - centre(X))) for a standard normal, including both tails."""
    cdf = ndtr(EDGES-1j*q[..., None])
    integrals = np.diff(cdf, axis=-1, prepend=0., append=1.)
    return np.exp(-q*q/2)*np.sum(integrals*np.exp(-1j*q[..., None]*CENTRES), axis=-1)


def channels(spectrum, n):
    """Each returned matrix multiplies the word coherences entry by entry."""
    ground, a, theta = spectrum
    turn = np.exp(-1j*n*theta)
    slope = a*abs(1-turn)
    q = slope[:, None]-slope
    phi = -n*clock.H*ground + a**2 @ turn.imag
    raw = np.exp(1j*(phi[:, None]-phi)-np.sum(q*q, axis=-1)/2)
    reg.check(raw, clock.wait(*spectrum, n)[1])
    recovered = binned_phase(q).prod(axis=-1)
    # A changed central electric phase leaves the two oscillator readouts unchanged.
    extra = np.exp(-1j*n*clock.H*ground)
    return dict(passive=raw, feedback=recovered,
                twice_ground=recovered*np.outer(extra, extra.conj()),
                position_copy=np.eye(len(ground)), label_plate=recovered)


def loss_bound(a, theta, n):
    """Worst entanglement infidelity over word inputs, including a reference."""
    span = np.ptp(a*abs(1-np.exp(-1j*n*theta)), axis=0).sum()
    return (span/32)**2 + 4*ndtr(-6.)


def joint(operators, gram, phases, axis):
    """Two signed ports around an arm-controlled shift of the cycle label."""
    shift = np.diag(reg.W**-reg.IDX)
    plate = (clock.TAGS*np.exp(1j*phases)) @ clock.TAGS.conj().T
    # The return shift commutes through every word-diagonal Kraus operator.
    alternate = shift.conj().T @ plate @ shift
    outputs = np.empty((2, 3, 3))
    for index, sign in enumerate((1, -1)):
        arm = (plate + sign*axis*alternate)/2
        for i, first in enumerate(operators[0]):
            v = arm @ first
            rho = gram*(v @ v.conj().T)/3
            for j, last in enumerate(operators[1]):
                outputs[index, i, j] = np.trace(last @ rho @ last.conj().T).real
    if outputs.min() < 0 or abs(outputs.sum()-1) > 1e-12:
        raise ArithmeticError("Invalid arm or port probabilities")
    return outputs


def scores(pilots, counts):
    """Unconditional signed scores by input label and mean retention over all labels."""
    if (counts.shape != (2, 3, 3) or pilots.shape != (2, 3)
            or any(t.dtype.kind not in "iu" or t.min() < 0 or t.max() > SHOTS
                   for t in (pilots, counts))
            or counts.sum() != SHOTS or np.any(pilots.sum(axis=1) != SHOTS)):
        raise ValueError("Incomplete records")
    if np.min(np.diff(np.sort(pilots/SHOTS))) <= 2*EPS:
        raise ValueError("Unresolved bypass order")
    x, y = pilots/SHOTS
    order, p = reg.read(x)
    w = 3*np.linalg.inv(p)
    signed = np.array([1., -1.]) @ counts.sum(axis=2)
    value = signed[order] @ w / SHOTS
    radius = 4*EPS*np.max(abs(w), axis=0)
    retention = reg.score(x, y, counts.sum(axis=0)/SHOTS, reg.I, EPS, EPS)
    return value, radius, retention


def panel(operators, gram, phases, wires, pilots, rng):
    receipts, means, radii = [], [], []
    for axis in (1., -1j):
        probability = joint(operators, gram, phases, axis)
        sample = rng.multinomial(SHOTS, probability[:, wires[0]][:, :, wires[1]].ravel())
        counts = sample.reshape(2, 3, 3)
        value, error, retain = scores(pilots, counts)
        receipts.append(dict(counts=counts, retention=retain))
        means.append(value)
        radii.append(error)
    measured = means[0] + 1j*means[1]
    uncertainty = np.hypot(*radii)
    if np.any(uncertainty >= abs(measured)):
        raise ValueError("Phase unresolved")
    # Sum both station ports. A moving word contributes exactly 3/4 to X dark.
    dark = int(receipts[0]["counts"][1].sum())
    upper = 1. if dark == SHOTS else betaincinv(dark+1, SHOTS-dark, 1-.001/PANELS)
    return dict(axes=receipts, quadratures=means, quadrature_radii=radii,
                motion_estimate=4*dark/(3*SHOTS), motion_upper=min(1., 4*upper/3),
                phases=np.angle(measured), phase_radii=np.arcsin(uncertainty/abs(measured)),
                predicted_retention=clock.transition(gram).trace()/3)


def report():
    data, _, fields, boundary, ops, delivery, probabilities, calibration = clock.source()
    reg.check(delivery, reg.I)
    spectrum = clock.spectrum(boundary, fields)
    wires = calibration["cable_orders"]
    rng = np.random.default_rng(SEED)
    pilots = np.array([rng.multinomial(SHOTS, p[w]) for p, w in zip(probabilities, wires, strict=True)])
    delays = {}
    for n in WAITS:
        tables = channels(spectrum, n)
        stations = {}
        for stage, s in (("source", slice(3)), ("receiver", slice(3, 6))):
            readings = {}
            for case in CASES:
                phases = np.array([pi/6, 0., 0.]) if case == "label_plate" else np.zeros(3)
                readings[case] = panel(ops, tables[case][s, s], phases, wires, pilots, rng)
            delta = np.linalg.eigvalsh(tables["passive"][s, s])[0]
            stations[stage] = dict(word_only_bell_ceiling=1-delta/2, readings=readings)
        delays[str(n)] = dict(six_word_loss_bound=loss_bound(*spectrum[1:], n), **stations)
    return reg.rounded(dict(run=data["run"], release=data["release"],
                            manifest_sha256=data["manifest_sha256"], component=reg.SEED,
                            seed=SEED, trials=SHOTS, frequency_radius=EPS,
                            pilot_counts=pilots, centres=CENTRES, bin_probabilities=WEIGHTS,
                            delays=delays))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
