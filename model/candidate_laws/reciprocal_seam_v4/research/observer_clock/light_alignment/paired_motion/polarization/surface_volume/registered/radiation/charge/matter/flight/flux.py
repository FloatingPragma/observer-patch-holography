"""Curvature of the excess work under a measured phase winding."""

from math import pi

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, eigsh

from .... import read
from ... import geometry, release, transport
from .. import plane, ring

DRIVES = ((1/256, 32), (1/512, 64))


def pilot():
    """Recover the field coefficient using the existing single field impulse."""
    layer = geometry.build()
    first = transport.launch(layer, layer.owners[geometry.GATES[0][0]], 1, 1)[2]
    raw = (round(float(first), 6)+np.array([-1, 1])*read.GAIN_ERROR)/3
    x = (2.25-np.sqrt(2.25**2-3.75*(1-raw)))/1.875
    if not 0 < min(x) <= max(x) < .8:
        raise ArithmeticError("Unresolved field clock")
    return x[::-1]


def forward(n, count, spin, link):
    h = ring.current(n, spin, 1)
    return sum(h[i, j]*(ring.add(2*n, count-1, i) @ ring.add(2*n, count-1, j).T)
               for i in range((link+1) % n, 2*n, n) for j in (link, n+link))


def links(n, q):
    return [sparse.kronsum(forward(n, n, -1, j), forward(n, n+q, 1, j), format="csr")
            for j in range(n)]


def driven(h, hops, phases):
    if len(hops) != len(phases):
        raise ValueError("Check every link")
    shift = sum(np.expm1(1j*u)*k for k, u in zip(hops, phases, strict=True))
    return h+shift+shift.conj().T


def spectra(h):
    init = np.random.default_rng(2026120202).normal(size=h.shape[0])
    values, states = eigsh(h, k=2, which="SA", v0=init, tol=1e-13)
    order = np.argsort(values)
    values, states = values[order], states[:, order]
    if np.max(np.linalg.norm(h @ states-states*values, axis=0)) > 1e-10:
        raise ArithmeticError("Check charge level")
    if values[1]-values[0] < .01:
        raise ArithmeticError("Check spin block")
    return values[0], states[:, 0]


def response_vector(h, hops, energy, state):
    """Solve on the ground-state complement. The derivative vector is imaginary."""
    forward_sum = sum(hops)
    source = (forward_sum-forward_sum.T) @ state

    def above(x):
        return h @ x-energy*x+state*(state @ x)

    inverse, flag = cg(LinearOperator(h.shape, matvec=above, dtype=float), source,
                       rtol=2e-13, atol=1e-14)
    if flag or np.linalg.norm(above(inverse)-source) > 1e-10:
        raise ArithmeticError("Check response equation")
    return inverse


def response(h, hops, energy, state):
    inverse = response_vector(h, hops, energy, state)
    forward_sum = sum(hops)
    source = (forward_sum-forward_sum.T) @ state
    return -2*state @ (forward_sum @ state)-2*source @ inverse


def sector(n, q):
    k, costs = ring.components(n, (n+q, n), 1)
    h = k+sparse.diags(plane.KAPPA*costs)
    energy, state = spectra(h)
    hops = links(n, q)
    slope = response(h, hops, energy, state)
    pure = np.zeros(n)
    pure[:2] = [.5, -.5]
    blank = spectra(driven(h, hops, pure))[0]
    turns = {}
    for u, _ in DRIVES:
        edge = np.zeros(n)
        edge[-1] = n*u
        on_link = spectra(driven(h, hops, edge))[0]
        uniform = spectra(driven(h, hops, np.full(n, u)))[0]
        turns[u] = (on_link-energy, uniform-energy)
    return dict(energy=energy, curvature=slope, blank=blank-energy, turns=turns)


def readout(rng, n, change, u, time, speed):
    # The free current has derivative norm c. Use the larger of the two loads.
    if (4*n+1)*plane.C*u*time >= pi:
        raise ArithmeticError("Clock cannot resolve the principal phase")
    amplitude = np.exp(-1j*change*time)
    counts = rng.binomial(read.TRIALS, (1+np.array([amplitude.real, amplitude.imag]))/2)
    angle, err, _ = read.read(counts)
    delta = (-angle+np.array([-err, err]))/time
    if delta[0] <= 0:
        raise ArithmeticError("Unresolved work response")
    # Invert the squared-energy test without consulting the resting work bin.
    inferred = (speed*u**2/delta[::-1]-delta[::-1])/2
    return dict(increment=delta, inferred=inferred)


def solve(n, speed):
    if n not in (3, 4):
        raise ValueError("Use the registered rings")
    levels = {q: sector(n, q) for q in (0, 1, -1)}
    generators = {home: np.random.default_rng([2026120202, home, 57-n])
                  for home in geometry.HOMES}
    neutral = levels[0]
    seen = {}
    for q in (1, -1):
        gap = levels[q]["energy"]-neutral["energy"]
        curvature = levels[q]["curvature"]-neutral["curvature"]
        measurements = {}
        for u, t in DRIVES:
            work = levels[q]["turns"][u][0]-neutral["turns"][u][0]
            measurements[u] = {home: readout(rng, n, work, u, t, speed)
                               for home, rng in generators.items()}
        rest = (round(gap/plane.WORK_BIN)+np.array([-.5, .5]))*plane.WORK_BIN
        seen[q] = dict(rest=rest, gap=gap, curvature=curvature,
                       product=gap*curvature, inferred=speed/curvature, at=measurements)
    return levels, seen


if __name__ == "__main__":
    field = pilot()
    print("field", field)
    for length in (4, 3):
        data, readings = solve(length, field)
        print(length, data)
        print(readings)
