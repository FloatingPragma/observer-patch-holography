"""Can a low energy arrival hide on the wall where the two surface names meet?"""

import json

import numpy as np
from scipy.linalg import svd

from ... import survey
from ...bulk import repeat
from .. import motion, transport
from . import continuum

PERIOD = 40
DIVISIONS = (1, 2, 4, 8, 16)


def shift(layers, step):
    """The two copies visit the ordered separations in opposite orders."""
    j = np.arange(2*layers)
    advance = j+step
    return np.where(advance//layers == j//layers, advance, 2*layers-1-j)


def taps(pattern):
    """Sum the direction effects for each change of separation at zero tangent pitch."""
    diff = pattern.directions[:, 2]-pattern.directions[:, 1]
    effects = (np.eye(2)+np.einsum("ia,abc->ibc", pattern.steps, transport.AXES))/2
    unit = np.min(pattern.rate)
    out = {}
    for step in np.unique(diff):
        select = diff == step
        total = np.einsum("i,ijk->jk", pattern.rate[select], effects[select])
        diag = np.rint(total.diagonal().real/unit).astype(int)
        np.testing.assert_allclose(total, unit*np.diag(diag), rtol=0, atol=1e-14)
        out[int(step)] = diag
    return unit, out


def normal(pattern, layers):
    """Normal reader, first polarization. The other polarization has Q transposed."""
    unit, weights = taps(pattern)
    labels = np.arange(2*layers)
    q = np.zeros((2*layers, 2*layers))
    for step, (up, down) in weights.items():
        dest = shift(layers, step)
        np.testing.assert_array_equal(shift(layers, -step)[dest], labels)
        if down != weights[-step][0]:
            raise ValueError("Check the two polarizations")
        q[labels, labels] += up
        q[labels, dest] -= up
    return unit*q


def tilted(pattern, layers, pitch, *, counter=False):
    """All sixteen attempts at fixed tangential pitch per step, including every miss."""
    j = np.arange(2*layers)
    index = np.minimum(j, 2*layers-1-j)
    sign = np.where(j < layers, 1, -1)
    q = np.zeros((2, len(j), 2, len(j)), complex)
    for d, v, w in zip(pattern.directions, pattern.steps, pattern.rate, strict=True):
        ahead = index+sign*(d[2]-d[1])
        blocked = (ahead < 0) | (ahead >= layers)
        dest = np.where(blocked, 2*layers-1-j, np.where(sign == 1, ahead, 2*layers-1-ahead))
        orientation = 1 if counter else sign
        phase = np.where(blocked, 1., np.exp(1j*orientation*(v[:2] @ pitch)))
        effect = w*(np.eye(2)+np.einsum("i,ijk->jk", v, transport.AXES))/2
        q[:, j, :, j] += effect
        q[:, j, :, dest] -= phase[:, None, None]*effect
    return q.reshape(2*len(j), 2*len(j))


def compare(pattern, n, mass):
    layers = PERIOD*n
    k = 2*np.pi/PERIOD
    speed = pattern.moment/2
    target = np.hypot(mass, speed*k)
    q = n*normal(pattern, layers)
    # The reference visits the two copies with opposite normal pitch.
    x = np.exp(1j*k*np.arange(2*layers)/(2*n))/np.sqrt(2*layers)
    z = n*continuum.matrix(pattern, np.array([0., 0., k/n]))[0, 0]
    residual = max(np.linalg.norm(q @ x-z*x), np.linalg.norm(q.T @ x-z.conjugate()*x))
    edge = np.min(pattern.rate)*k/np.sqrt(2*layers)
    if residual > edge+1e-12:
        raise ValueError("Check the four wall crossings")
    u, s, _ = svd(q, full_matrices=False)
    weights = abs(u.T @ x)**2
    energy = np.hypot(mass, s)
    weight = (1+mass/energy)/2
    stop = continuum.STOP
    response = np.sum(weights*weight*np.exp(-1j*stop*energy))
    predicted = (1+mass/target)/2*np.exp(-1j*stop*target)
    spread = np.sqrt(weights @ (energy-target)**2)
    bound = np.sqrt(2)*edge+continuum.price_bound(mass, speed, k, n)
    if spread > bound+1e-11 or abs(response-predicted) > (stop+1/(2*mass))*bound+1e-10:
        raise ValueError("The reflecting reader missed its continuum bound")
    # Largest probability on either outside layer over the whole selected subspace.
    selected = u[:, energy <= target+.001]
    both = selected[[0, layers-1, layers, -1]]
    outside = np.linalg.norm(both, ord=2)**2
    return dict(layers=layers, pitch=k, mass=mass, target=target, residual=residual, bound=bound,
                rms=spread, modes=selected.shape[1], surface=outside,
                amplitude=np.array([response.real, response.imag]),
                goal=np.array([predicted.real, predicted.imag]))


def run():
    data = survey.recover()
    homes = {}
    patterns = [repeat.recover(data, optical)[0] for optical in (True, False)]
    for name in ("directions", "steps", "rate"):
        np.testing.assert_array_equal(getattr(patterns[0], name), getattr(patterns[1], name))
    spectrum = {}
    for n in DIVISIONS:
        bank = continuum.bank(patterns[0], n, True)
        mass = n*continuum.costs(bank, 0.)["add"]
        spectrum[n] = compare(patterns[0], n, mass)
    for home in data.homes:
        rng = np.random.default_rng([2026120202, home, 20])
        records = {}
        for n, row in spectrum.items():
            signs = np.array([1., -1.])
            hits = motion.draw(rng, (1+signs*row["amplitude"])/2)
            observed = signs*(2*hits/motion.COPIES-1)
            speed_bound = continuum.STOP+1/(2*row["mass"])
            uncertainty = speed_bound*row["bound"]+2*motion.pad()+1e-10
            if max(abs(observed-row["goal"])) > uncertainty:
                raise ValueError("Check the measured return")
            records[n] = dict(hits=hits, observed=observed, width=uncertainty)
        homes[home] = records
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES,
                spectrum=spectrum, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
