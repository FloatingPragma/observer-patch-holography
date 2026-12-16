"""Standing waves in three bounded directions with the same local mirrors."""

import json

import numpy as np

from .... import survey
from ... import transport
from .. import continuum
from . import routing

UNITS = np.array([np.sqrt(3), 1., 1.])/2
PERIOD = 64
DIVISIONS = (1, 4, 16, 64, 256, 1024)


def steps(ports):
    d = np.rint(ports.directions/UNITS).astype(int)
    np.testing.assert_allclose(d*UNITS, ports.directions, rtol=0, atol=1e-14)
    if np.any(d.sum(axis=1) % 2) or np.max(abs(d)) > 2:
        raise ValueError("Check parity and reach")
    return d


def quadrature(length):
    """Preserve each sum of sin², sin cos and cos² within a single parity class."""
    if length < 8 or length % 2:
        raise ValueError("Use an even number of layers at least eight")
    address = [1, 2, length-1, length]
    phase = np.pi*(np.asarray(address)-.5)/length
    factors = list(np.column_stack((np.sin(phase), np.cos(phase))))
    for start in (3, 4):
        angle = np.pi*(np.arange(start, length-1, 2)-.5)/length
        basis = np.column_stack((np.sin(angle), np.cos(angle)))
        # Every interior point in this class has the same possible exits.
        # The two rows represent the quadratic sum over the entire class.
        factors.extend(np.linalg.cholesky(basis.T @ basis).T)
        address.extend([start, start])
    i = np.indices((8, 8, 8)).reshape(3, -1).T
    sites = np.array(address)[i]
    use = sites.sum(axis=1) % 2 == 0
    return sites[use], np.array(factors)[i[use]]


def pair(sine, cosine, r, v):
    first = sine.prod(axis=1)
    derivatives = cosine*np.roll(sine, 1, axis=1)*np.roll(sine, 2, axis=1)
    x, y, z = (derivatives*v).T
    lower = np.column_stack((r*first+z, x+1j*y))/np.hypot(r, np.linalg.norm(v))
    upper = np.column_stack((first, np.zeros_like(first)))
    return lower, upper


def symbol(ports, length):
    angles = steps(ports).sum(axis=1)*np.pi/length
    r = ports.weights @ np.sin(angles/2)**2
    v = (ports.weights*np.sin(angles)/2) @ ports.directions
    return r, v


def residuals(ports, length):
    """Sum the two transfer residuals over every frame, including edges and corners."""
    sites, factors = quadrature(length)
    directions = steps(ports)
    dest = sites[:, None, :]+directions
    missing = ((dest < 1) | (dest > length)).any(axis=2)
    _, _, flips = routing.rule(ports, missing, 8)
    frames = routing.signs(8)
    r, v = symbol(ports, length)
    s = np.hypot(r, np.linalg.norm(v))
    squares = np.zeros(2)
    norm = np.zeros(2)
    for frame in frames:
        sn, cs = factors[:, :, 0]*frame, factors[:, :, 1]
        a, b = pair(sn, cs, r, v)
        qb = np.zeros_like(b, dtype=complex)
        qa = np.zeros_like(a)
        for k, physical in enumerate(ports.directions):
            d = physical*frame
            angle = directions[k]*frame*np.pi/length
            c, t = np.cos(angle), np.sin(angle)
            next_sn = sn*c+cs*t
            next_cs = cs*c-sn*t
            blocked = missing[:, k]
            next_sn[blocked] = sn[blocked]*frames[flips[blocked, k]]
            next_cs[blocked] = cs[blocked]
            other_a, other_b = pair(next_sn, next_cs, r, v)
            matrix = np.einsum("i,ijk->jk", d, transport.AXES)
            w = ports.weights[k]/2
            qa += w*(a-other_a) @ (np.eye(2)+matrix).T
            qb += w*(b-other_b) @ (np.eye(2)-matrix).T
        squares += [np.linalg.norm(qa-s*b)**2, np.linalg.norm(qb-s*a)**2]
        norm += [np.linalg.norm(a)**2, np.linalg.norm(b)**2]
    np.testing.assert_allclose(norm, length**3/2, rtol=1e-12, atol=0)
    return dict(singular=s, residual=np.sqrt(squares/norm))


def bound(ports, n, mass, speed):
    length = PERIOD*n
    result = residuals(ports, length)
    k = np.pi/(PERIOD*UNITS)
    target = np.hypot(mass, speed*np.linalg.norm(k))
    bulk = np.hypot(mass, n*result["singular"])
    width = n*np.linalg.norm(result["residual"])+abs(bulk-target)
    predicted = (1+mass/target)/2*np.exp(-1j*continuum.STOP*target)
    return dict(**result, layers=length, pitch=k, target=target, bulk=bulk,
                rms_bound=width, width=width*(continuum.STOP+1/(2*mass)),
                prediction=[predicted.real, predicted.imag])


def run():
    data = survey.recover()
    homes = {}
    contact = continuum.calibration()["fit"]
    for i, home in enumerate(data.homes):
        ports = transport.build(data, i == 0)
        homes[home] = {n: bound(ports, n, 3*contact["chi"], 3*contact["exchange"]/16)
                       for n in DIVISIONS}
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
