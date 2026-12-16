"""Distinguish a wall mode from a bulk charge with the same rest reading."""

import json

import numpy as np
from scipy.linalg import eigh

from ... import survey
from ...bulk import repeat
from .. import motion
from . import continuum, slab

PITCH = .25
DEPTH = slab.PERIOD/2
DIVISIONS = (1, 2, 4, 8)
TAGS = ("minus", "plus")


def returns(energy, weights, mass):
    """Retain the unoccupied fraction of the B seat in the amplitude."""
    z = (1+mass/energy)/2
    phase = z*np.exp(-1j*continuum.STOP*energy)
    amplitude = phase @ weights
    return dict(accepted=z @ weights, quadratures=np.column_stack((amplitude.real, amplitude.imag)))


def limit(mass, speed, counter, modes=2048):
    """Even standing waves on the doubled interval. Integrate the launch profile."""
    p = PITCH
    j = np.arange(1, modes+1)
    q = np.pi*j/DEPTH
    norm = np.sqrt(2*p/(-np.expm1(-2*p*DEPTH)))
    projection = norm*p*(1-(-1.)**j*np.exp(-p*DEPTH))/(p*p+q*q)
    if counter:
        base = norm*(1-np.exp(-p*DEPTH))/(p*np.sqrt(DEPTH))
        coefficients = np.r_[base, projection*np.sqrt(2/DEPTH)]
        weights = np.column_stack((coefficients**2, coefficients**2))
        frequencies = np.hypot(p, np.r_[0., q])
    else:
        # The minus tag is already a wall eigenvector. The plus tag
        # has the same depth profile but the opposite boundary derivative.
        fundamental = p*DEPTH/np.sinh(p*DEPTH)
        overlap = 2*projection*np.sqrt(2/(DEPTH*(1+(p/q)**2)))
        weights = np.zeros((modes+1, 2))
        weights[0] = [1., fundamental**2]
        weights[1:, 1] = overlap**2
        frequencies = np.r_[0., np.hypot(p, q)]
    remainder = 1-weights.sum(axis=0)
    if min(remainder) < -1e-12 or max(remainder) > 1e-7:
        raise ValueError("Check the wall expansion")
    energy = np.hypot(mass, speed*frequencies)
    return dict(lowest=energy[0], fractions=weights[0], remainder=remainder,
                **returns(energy, weights, mass))


def packet(layers, n, pitch=PITCH):
    """A fixed exponential in measured depth, with the two eigenvectors of sigma_y."""
    j = np.arange(2*layers)
    distance = (np.minimum(j, 2*layers-1-j)+.5)/(2*n)
    envelope = np.exp(-pitch*distance)
    y = np.array([[1., 1.], [-1j, 1j]])
    launch = np.kron(y, envelope[:, None])/np.linalg.norm(envelope)/np.sqrt(2)
    return distance, launch


def read(pattern, n, mass, counter):
    layers = slab.PERIOD*n
    k = np.array([PITCH, 0.])
    q = n*slab.tilted(pattern, layers, k/n, counter=counter)
    distance, x = packet(layers, n)
    values, u = eigh(q @ q.conj().T)
    if values.min() < -1e-10:
        raise ValueError("Negative squared transfer")
    energy = np.sqrt(mass**2+values)
    weights = abs(u.conj().T @ x)**2
    np.testing.assert_allclose(weights.sum(axis=0), 1., atol=1e-11, rtol=0)
    low = weights[:2].sum(axis=0)
    near = np.tile(distance < 2., 2)
    projected = u[:, :2] @ (u[:, :2].conj().T @ x[:, 0])
    return dict(first=energy[:2], next=energy[2], fractions=low,
                near=np.linalg.norm(projected[near])**2/low[0],
                residual=np.linalg.norm(q.conj().T @ x, axis=0),
                **returns(energy, weights, mass))


def compare_tags(rng, reading):
    signs = np.array([1., -1.])
    hits = motion.draw(rng, (1+signs*reading["quadratures"])/2)
    observed = signs*(2*hits/motion.COPIES-1)
    if np.max(abs(observed-reading["quadratures"])) > 2*motion.pad():
        raise ValueError("Quadratures exceed count allowance")
    return dict(hits=hits, observed=observed, difference=observed[0]-observed[1])


def run():
    data = survey.recover()
    homes = {}
    patterns = [repeat.recover(data, optical)[0] for optical in (True, False)]
    for name in ("directions", "steps", "rate"):
        np.testing.assert_array_equal(getattr(patterns[0], name), getattr(patterns[1], name))
    pattern = patterns[0]
    reference = continuum.calibration()
    mass = 3*reference["fit"]["chi"]
    speed = pattern.moment/2
    spectra = {}
    for name, counter in (("tangent", False), ("counter", True)):
        theory = limit(mass, speed, counter)
        rows = {}
        for n in DIVISIONS:
            device = continuum.bank(pattern, n, True)
            m = n*continuum.costs(device, 0.)["add"]
            if abs(m-mass) > 1e-12:
                raise ValueError("Check the fork and contact prices")
            rows[n] = read(pattern, n, m, counter)
        spectra[name] = dict(theory=theory, readings=rows)
    for home in data.homes:
        rng = np.random.default_rng([2026120202, home, 21])
        table = {}
        for name, record in spectra.items():
            table[name] = {n: compare_tags(rng, row) for n, row in record["readings"].items()}
        homes[home] = table
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES, pitch=PITCH,
                tags=TAGS, depth=DEPTH, spectra=spectra, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
