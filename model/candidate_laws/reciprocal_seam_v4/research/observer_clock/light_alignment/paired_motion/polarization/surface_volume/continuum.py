"""The single charged band of a homogeneous pair of surface registers."""

import json

import numpy as np
from scipy.linalg import expm

from .......openwave.row_23 import blind_gap
from ... import survey
from ...bulk import repeat
from .. import motion, transport
from ..fixed_fork import fork

BEARINGS = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., -2., 2.]])/16
DIVISIONS = (1, 2, 4, 8, 16, 32)
STOP = 46


def surfaces(pattern, angle):
    """Two face phases on each step. Share the phase of the common address."""
    h, left, right = pattern.directions.T
    z = (.5*h*angle[0]+left*angle[1], .5*h*angle[0]+right*angle[2])
    return np.exp(1j*z[0])*np.exp(1j*z[1])


def matrix(pattern, k):
    d = pattern.steps
    p = (np.eye(2)+np.einsum("ia,abc->ibc", d, transport.AXES))/2
    phase = surfaces(pattern, repeat.BASIS @ k)
    return np.einsum("i,iab->ab", pattern.rate*(1-phase), p)


def bank(pattern, n, scaled):
    """The scaled alternative changes the electric cost per local count."""
    links, gain = fork.capacity(pattern.rate.sum())
    factor = n if scaled else 1
    tree = fork.Fork(links*factor, None)
    if abs(9*len(tree.trunk)/fork.UNIT/factor-gain) > 1e-12:
        raise ValueError("The charged trunk changed relative to the exchange")
    return tree, gain, factor


def costs(bank, s, counts=0):
    tree, gain, factor = bank
    # Change every electric contribution together. The neutral exchange
    # coefficient and the two conjugate phase settings stay fixed.
    terms = tree.terms(gain, s)
    h = (terms["trunk"]+terms["terminal"])/factor+terms["holding"]
    labels = [fork.WORDS.index(x) for x in ((2, 3), (0, 3), (1, 3), (0, 1))]
    h = h[np.ix_(labels, labels)]
    values, modes = np.linalg.eigh(h[1:3, 1:3])
    idle = modes[:, 0]
    visit = np.linalg.matrix_power(expm(-1j*h), counts)
    held = np.vdot(idle, visit[1:3, 1:3] @ idle)
    returned = abs(idle[0])**2*held.conjugate()*visit[3, 3]
    return dict(add=(h[3, 3].real-values[0]), hole=(h[0, 0].real-values[0]),
                weight=abs(modes[1, 1])**2, returned=returned)


def price_bound(m, speed, cutoff, n):
    return speed**2*cutoff**4/(6*m*n**2)


def measure(pattern, n, k, device, rng):
    q = matrix(pattern, k/n)
    singular = np.linalg.svd(q, compute_uv=False)
    if abs(singular[0]-singular[1]) > 1e-12:
        raise ValueError("Check the two charged polarizations")
    receipt = costs(device, singular[0], STOP*n)
    if abs(receipt["add"]-receipt["hole"]) > 1e-12:
        raise ValueError("The price depends on charge sign")
    energy = receipt["add"]*n
    # Compare an added B seat with a parked reference in a filled bank.
    # Projection onto the empty band can fail. The amplitude includes
    # that weight at both ends and every miss is retained.
    z = receipt["returned"]
    if abs(z-receipt["weight"]*np.exp(-1j*STOP*energy)) > 1e-10:
        raise ValueError("Check the full and parked phase histories")
    hits = motion.draw(rng, np.array([(1+z.real)/2, (1-z.imag)/2]))
    reading = 2*hits/motion.COPIES-1
    return dict(energy=energy, residue=receipt["weight"], counts=hits,
                returned=np.array([reading[0], -reading[1]]))


def calibration():
    """Keep the contact readings separate from the fork comparison."""
    data = [blind_gap.measure(e) for e in (0, -1, -3)]
    fit = blind_gap.decode(data[0][:2], data[1][:2])
    np.testing.assert_allclose(fit["predict_third"], data[2][:2], rtol=0, atol=1e-12)
    return dict(address=blind_gap.BC, rates=data, fit=fit)


def contact(g, d):
    """Hop and odd rate on the two material words with the mean phase removed."""
    wave = expm(-1j*np.array([[-d, -g], [-g, d]]))[:, 0]
    return np.array([abs(wave[1])**2, .5-(wave[0].conj()*wave[1]).real])


def resolve(pattern, rng):
    reference = calibration()
    g = reference["fit"]["exchange"]
    m = 3*reference["fit"]["chi"]
    speed = 3*g/16
    if abs(speed-pattern.moment/2) > 1e-12:
        raise ValueError("Check the independent contact comparison")
    results = {}
    fixed = bank(pattern, 1, False)
    for n in DIVISIONS:
        scaled = bank(pattern, n, True)
        probe = contact(g, 1.5*m/n)
        row = dict(fixed_rest=n*costs(fixed, 0.)["add"], contact=probe,
                   scaled_rest=n*costs(scaled, 0.)["add"],
                   trunk=len(scaled[0].trunk), directions=[])
        for k in BEARINGS:
            cutoff = np.linalg.norm(k)
            target = np.hypot(m, speed*cutoff)
            z = (1+m/target)/2*np.exp(-1j*STOP*target)
            delta = price_bound(m, speed, cutoff, n)
            width = (STOP+1/(2*m))*delta+2*motion.pad()+1e-10
            observed = measure(pattern, n, k, scaled, rng)
            control = measure(pattern, n, k, fixed, rng)
            error = max(abs(observed["returned"]-[z.real, z.imag]))
            if error > width or abs(observed["energy"]-target) > delta+1e-12:
                raise ValueError("The refinement missed the predicted packet bound")
            row["directions"].append(dict(goal=target, fixed=control, scaled=observed,
                                          energy_bound=delta, width=width, error=error))
        results[n] = row
    return dict(reference=reference, speed=speed, bias=m, rows=results)


def run():
    data = survey.recover()
    homes = {}
    for j, home in enumerate(data.homes):
        pattern, stencil = repeat.recover(data, j == 0)
        rng = np.random.default_rng([2026120202, home, 18])
        homes[home] = dict(domain=stencil, spectrum=resolve(pattern, rng))
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
