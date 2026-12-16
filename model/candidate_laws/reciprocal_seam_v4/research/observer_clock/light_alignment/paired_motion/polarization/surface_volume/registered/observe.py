"""Check the frozen arrivals with angular integration of the momentum response."""

import json

import numpy as np
from scipy.special import spherical_jn

from .... import survey
from ....bulk import repeat
from ... import transport
from ...fixed_fork import fork
from . import crossing, predict


def modes(normal):
    u = np.eye(2)[0]
    sigma = np.tensordot(normal, transport.AXES, 1)
    gamma = np.kron([[0., 1j], [-1j, 0.]], sigma)
    beta = np.kron(np.diag([-1., 1.]), np.eye(2))
    x = np.kron([[0., 1.], [1., 0.]], np.eye(2))
    probes = np.stack((np.r_[0*u, u], np.r_[u, u]/np.sqrt(2),
                       np.r_[u, -1j*sigma @ u]/np.sqrt(2),
                       np.r_[u, 1j*sigma @ u]/np.sqrt(2)))
    return probes, gamma, beta, x


def kernel(axis, normal, terms, panels=4096):
    """Integrate the difference from the massless pulse in neutral length units."""
    a, t = crossing.RADII[axis], crossing.TIMES[axis]
    x, w = np.polynomial.legendre.leggauss(12)
    p = (np.pi*(np.arange(panels)[:, None]+(1+x)/2)).ravel()
    weight = 3*a*np.tile(w, panels)*spherical_jn(1, a*p)**2
    energy = np.hypot(p, np.linalg.norm(terms))
    diff = np.sin(t*energy)/energy-np.sin(t*p)/p
    scalar = np.cos(t*energy)-np.cos(t*p)
    j = spherical_jn(0, p)
    # Exact neutral shell for the two ball windows, in their overlap time.
    r = abs(1-t)
    if r >= 2*a:
        raise ValueError("Check the shell and detector overlap")
    shell = 2*a*a/5-r*r/2+r**3/(4*a)-r**5/(80*a**3)
    slope = (1-t)*(1-3*r/(4*a)+r**3/(16*a**3))
    sine = shell/2+weight @ (j*diff)
    time = slope/2+weight @ (j*scalar)
    motion = (shell+slope)/2+weight @ (p*spherical_jn(1, p)*diff)
    _, gamma, beta, exchange = modes(normal)
    return time*np.eye(4)+motion*gamma-1j*sine*(terms[0]*beta+terms[1]*exchange)


def propagate(axis, normal, terms, panels=4096):
    probes = modes(normal)[0]
    matrix = kernel(axis, normal, terms, panels)
    return np.einsum("ij,jk,ik->i", probes.conj(), matrix, probes)


def record(ideal, expected, rng, first):
    real = crossing.draw(rng, ideal.real)
    values = crossing.contrast(real)
    result = dict(real=real, observed=values, real_error=abs(values-expected["real"]),
                  margin=expected["radius"]-abs(values-expected["real"]))
    if not first:
        imaginary = crossing.draw(rng, ideal[:2].imag)
        seen = crossing.contrast(imaginary)
        error = abs(seen-expected["imaginary"])
        result.update(imaginary=imaginary, observed_imaginary=seen, imaginary_error=error,
                      imaginary_margin=expected["imaginary_radius"]-error)
    return result


def run():
    data = survey.recover()
    prior = predict.run()
    out = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        terms = crossing.emulator(pattern)
        rng = np.random.default_rng([2026120202, home, 32])
        missing = np.random.default_rng([2026120202, home, 33])
        trained = prior["homes"][home]
        tests = []
        for axis, face in enumerate(trained["faces"]):
            full = propagate(axis, face["normal"], terms)
            same = crossing.signal(axis, terms)
            np.testing.assert_allclose(full, same, rtol=0, atol=2e-10)
            other = crossing.signal(axis, np.array([fork.supply.price(fork.partition())[1], 0.]))
            blank = crossing.signal(axis, np.zeros(2))
            expected = trained["held"][axis]
            trial = record(full, expected, rng, axis == 0)
            cut = crossing.draw(missing, np.zeros(6))
            tests.append(dict(face=face, trial=trial, blocked=cut,
                              cut_error=max(abs(crossing.contrast(cut))),
                              uniform_cost_imaginary=other[:2].imag,
                              neutral_imaginary=blank[:2].imag))
        out[home] = dict(tests=tests, fit=trained["fit"])
    return dict(manifest=prior["manifest"], extract=prior["extract"],
                contacts=prior["contacts"], shots=crossing.SHOTS, homes=out)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
