"""Coherent work ports on the charge control with the transverse writes cancelled."""

from math import log, sqrt

import numpy as np
from scipy.sparse import bmat, diags, vstack
from scipy.sparse.linalg import expm_multiply, splu

from ..impulse import receiver
from ..joined import records, threshold
from ..joint_price import bath
from . import limits, reader


def rows(data, prices):
    """One placement minimum and one transported difference per active link."""
    a, b = data.edges.T
    k = np.arange(len(a))
    size = len(prices)
    # threshold.blocks assumes a square matrix. Use the actual number of rows.
    def blocks(dest, turns):
        return threshold.blocks(k, dest, turns, max(size, len(k)))[:2*len(k), :2*size]

    hop = blocks(b, np.broadcast_to(np.eye(2), data.turns.shape))-blocks(a, data.turns)
    return vstack((diags(np.sqrt(np.repeat(prices, 2))), sqrt(bath.G)*hop), format="csr")


def coordinates(points, edges):
    a, b = edges.T
    step = np.linalg.norm(points[a]-points[b], axis=1).max()
    if not step > 0:
        raise ValueError("No direction in the work record")
    return points/step


def commands(x, edges, q=float(limits.Q)):
    """Six settings in three orthogonal directions. Split equally between reporters."""
    a, b = edges.T

    def phase(sites):
        z = np.exp(1j*q*sites)
        return np.column_stack((z, z.conj())).repeat(2, axis=0)

    site = phase(x)
    middle = phase((x[a]+x[b])/2)
    ends = (phase(x[a])+phase(x[b]))/2
    return dict(midpoint=np.vstack((site, middle)), endpoints=np.vstack((site, ends)))


def prices(recovery, work, energy):
    """Unconditional probabilities and the price implied by the conditional mean gain."""
    gain = work/recovery-energy
    if not (0 < recovery <= 1+1e-10 and gain > 0):
        raise ValueError("Unresolved positive recoil")
    inertial = (float(limits.Q**2)/gain-gain)/2
    return dict(recovery=float(recovery), gain=float(gain), inertia=float(inertial))


def bank(two, four, park):
    """Independent synthetic yes/no records per stop. Forecast the withheld run."""
    n = 2**18
    rng = np.random.default_rng([2026120113, park])
    hits = int(rng.binomial(n, two))
    prediction = reader.line(hits, n, .0025)
    test = int(rng.binomial(n, four))
    a, b = prediction["four"]
    pad = sqrt(log(800)/(2*n))
    return dict(trials=n, hits=hits, forecast=prediction, withheld=test,
                compatible=bool(a-pad <= test/n <= b+pad))


def motion(h, energy, x, released, psi):
    """Credit, spread and independent charge positions. End with the zero command."""
    strength = np.linalg.norm(released, axis=0)
    if not np.all(strength > 0):
        raise ValueError("Missing recovery")
    raw = np.column_stack((released/strength, psi))
    states = expm_multiply(-1j*h, raw, start=0, stop=2, num=3)
    positions = abs(states).transpose(0, 2, 1)**2 @ x.repeat(2, axis=0)
    v, w = np.diff(positions, axis=0)
    np.testing.assert_allclose(states[2], expm_multiply(-1j*h, states[1]), atol=1e-12, rtol=0)
    np.testing.assert_allclose((abs(states)**2).sum(axis=1), 1., atol=1e-12, rtol=0)
    if np.linalg.norm([v[-1], w[-1]]) > 1e-9:
        raise ValueError("Drift on the zero command")
    action = h @ raw[:, :-1]
    means = np.einsum("ij,ij->j", raw[:, :-1].conj(), action).real
    spread = np.linalg.norm(action-means*raw[:, :-1], axis=0)
    if not np.all(means > energy):
        raise ValueError("Check sign of measured gain")
    speed = np.sqrt(1-(energy/means)**2)
    scale = speed/np.linalg.norm(v[:-1], axis=1)
    return dict(recovery=(strength**2).tolist(), gain=(means-energy).tolist(), scale=scale.tolist(),
                spread=spread.tolist(), expected=speed.tolist(), first=v[:-1].tolist(),
                second=w[:-1].tolist(), drift=float(np.linalg.norm([v[-1], w[-1]])),
                change=np.linalg.norm(w[:-1]-v[:-1], axis=1).tolist())


def compare(data, held, charts, park):
    h, psi, stationary = receiver.stationary(data, held)
    energy = stationary["energy"]
    j = rows(data, held)
    gram = j.conj().T @ j
    if np.max(abs(gram-h).sum(axis=1)) > 1e-12 or max(held)+6*bath.G >= limits.CAP:
        raise ValueError("Check price operator and work reserve")
    inverse = splu(h.tocsc())
    drive = bmat([[None, j.conj().T], [j, None]], format="csr")
    start = np.r_[psi, np.zeros(j.shape[0])]
    marks = expm_multiply(-1j*drive, start, start=0, stop=4, num=5)[:, len(psi):]
    taps = (abs(marks)**2).sum(axis=1)
    np.testing.assert_allclose(taps, np.sin(np.arange(5)*sqrt(energy))**2, atol=1e-10, rtol=0)
    if abs(taps[4]-4*taps[2]*(1-taps[2])) > 1e-10:
        raise ValueError("Prediction of four-count tap fails")
    signs = records.vacuum_signs(psi, data, np.zeros((len(data.edges), 1)))
    link = float(np.linalg.norm(marks[2, len(psi):])**2)
    if abs(link-taps[2]*records.hopping(signs)/energy) > 1e-10:
        raise ValueError("Kinetic tag disagrees with odd signs")
    output = dict(energy=energy, two=float(taps[2]), four=float(taps[4]), kinetic_tag=link,
                  sample=bank(taps[2], taps[4], park))
    blank_return = expm_multiply(3j*drive, np.r_[np.zeros(len(psi)), marks[3]])[:len(psi)]
    np.testing.assert_allclose(blank_return, psi*taps[3], rtol=0, atol=1e-10)
    blank_return /= np.linalg.norm(blank_return)
    for name, points in charts.items():
        results = {}
        x = coordinates(points, data.edges)
        for rule, phase in commands(x, data.edges).items():
            # For a stationary line the input inverse square root is scalar.
            column = j.conj().T @ (phase*(j @ psi)[:, None])/sqrt(energy)
            work = np.linalg.norm(column)**2/6
            ok = np.vdot(column, inverse.solve(column)).real/6
            # A flagged transfer in three counts, a phase and the complete reverse pulse.
            tagged = phase*marks[3, :, None]
            blank = np.zeros((len(psi), 6), complex)
            delivered = expm_multiply(3j*drive, np.vstack((blank, tagged)))[:len(psi)]
            pulse = np.linalg.norm(delivered)**2/6
            cost = np.vdot(delivered, h @ delivered).real/6
            results[rule] = dict(normalized=prices(ok, work, energy),
                                 pulse=prices(pulse, cost, energy))
            if rule == "midpoint":
                results["motion"] = motion(h, energy, x, delivered, blank_return)
        output[name] = results
    return output
