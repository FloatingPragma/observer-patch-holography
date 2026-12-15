"""Measure charge current and work on separate copies of the ten-holder guide."""

import json
from dataclasses import dataclass
from math import acos, cos, hypot, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import expm

from ....dynamics import WORK_PER_PHASE
from ....openwave.row_23 import guide_price
from ....openwave.row_30 import waves

PITCHES = (0., .025, -.025, .1, -.1, .2, 1., 2.4)
HOMES = (2, 3)


@dataclass
class Guide:
    sector: object
    ix: np.ndarray
    gain: float = 1.

    def generator(self, visit):
        h = self.sector._generator(self.sector.layers[visit])
        electric = np.diag(self.sector.electric)
        return electric+self.gain*(h-electric)

    def visit(self, n, launch):
        if self.gain == 1:
            return self.sector.evolve(n, launch)
        x = launch
        for j in range(n):
            x = expm(-1j*self.generator(j % 2)) @ x
        return x

    def work(self, x, visit):
        w = self.sector.work(x, self.sector.layers[visit])
        return np.array([w["field"], self.gain*w["exchange"]])/WORK_PER_PHASE

    def meter(self):
        """Price the occupied doublet using the field and the live exchange."""
        h = self.generator(0)[np.ix_(self.ix, self.ix)]
        if not np.allclose(h, np.kron(np.eye(5), h[:2, :2]), rtol=0, atol=1e-13):
            raise ValueError("The preparation needs five equivalent live contacts")
        return np.linalg.eigh(h[:2, :2])

    def contact(self):
        x = self.visit(1, np.eye(10)[self.ix[4]])[self.ix]
        return float(abs(x[5])**2), float(abs(x[4]-x[5])**2/2)


def branch(p, odd, k, sign):
    """Design the source without any moving work, return or current records."""
    c, g, d = guide_price.decode(p, odd)
    w = hypot(g, d/2)
    if not (0 < w < pi/2 and -1 < c < 1 and sign in (-1, 1)):
        raise ValueError("Expected a split contact on the short branch")
    b = d*sin(w)/(2*w)
    a = np.array([[cos(w)+1j*b, 1j*sqrt(p)], [1j*sqrt(p), cos(w)-1j*b]])
    phase = np.diag([1., -np.exp(-1j*k)])
    u = phase.conj().T @ a @ phase @ a
    z, v = np.linalg.eig(u)
    ray = v[:, np.argmin(sign*z.imag)]
    omega = acos(c-p*(1-cos(k)))
    return ray, dict(velocity=sign*p*sin(k)/(2*sin(omega)),
                     excess=sign*w*tan(omega/2)/tan(w), gap=2*w)


def exchange(x, basis, cell):
    """Swap the store with one occupied A doublet, acting trivially on a miss.

    The first index of x follows PATH, the second is the store level.
    The two rows on each pair include the corresponding electric writes.
    """
    y = x.copy()
    rows = slice(2*cell, 2*cell+2)
    y[rows] = basis @ (basis.conj().T @ x[rows]).T
    return y


def release(guide, basis, source, k):
    """The source is one qubit. Spread the occupied pair after the swap."""
    pair = np.zeros((10, 2), complex)
    pair[:2] = np.outer(basis[:, 0], source)
    loaded = exchange(pair, basis, 0)
    if np.linalg.norm(loaded[:, 1]) > 1e-12:
        raise ValueError("Source kept part of the launch")
    launch = np.zeros(10, complex)
    # First column of the unitary Fourier transform with a diagonal phase.
    phases = np.exp(1j*(pi+k)*np.arange(-2, 3))/sqrt(5)
    launch[guide.ix] = np.kron(phases, loaded[:2, 0])
    return launch


def read(guide, basis, x, cell):
    """One local store on a fresh stopped copy. Keep both hits and the miss."""
    pair = np.column_stack((x[guide.ix], np.zeros(10)))
    received = exchange(pair, basis, cell)
    hit = (abs(received[2*cell:2*cell+2])**2).sum(axis=0)
    miss = sum(abs(received[j, 0])**2 for j in range(10) if j//2 != cell)
    return np.array([*hit, miss])


def currents(guide, first, last, cell):
    """Both ends of the incoming B link. Order is sender, receiver."""
    q = guide.ix[2*cell-1:2*cell+1]
    return np.array([abs(first[q])**2, abs(last[q])**2])


def episode(guide, k, sign, marked=False):
    """Return frequencies on separate banks. Resolve both contact switches."""
    energy, basis = guide.meter()
    gap = float(energy[1]-energy[0])
    ray, forecast = branch(*guide.contact(), k, sign)
    source = basis.conj().T @ ray
    cost = gap*abs(source[1])**2
    inputs = [(1., source)]
    if marked:
        inputs = list(zip(abs(source)**2, np.eye(2), strict=True))
    taps = np.zeros((5, 3))
    cuts = np.zeros((2, 2, 2))
    bills = np.zeros((6, 2))
    local = np.zeros((2, 2))
    for weight, vector in inputs:
        x = release(guide, basis, vector, k)
        y, z = (guide.visit(n, x) for n in (1, 2))
        for j, (v, t) in enumerate(((x, 0), (y, 0), (y, 1), (z, 1), (z, 0))):
            bills[j] += weight*guide.work(v, t)
        # Discharge at all five distinct receivers with fresh empty stores.
        # The lower remains in the low port wherever it arrived.
        for cell in range(5):
            taps[cell] += weight*read(guide, basis, z, cell)
        for j, cell in enumerate(HOMES):
            cuts[j] += weight*currents(guide, y, z, cell)
            local_pair = np.zeros(10, complex)
            seats = guide.ix[2*cell:2*cell+2]
            local_pair[seats] = z[seats]
            prob = np.linalg.norm(local_pair)**2
            if prob:
                local[j] += weight*prob*guide.work(local_pair/sqrt(prob), 0)
    resting = np.zeros(10, complex)
    resting[guide.ix[:2]] = basis[:, 0]
    bills[5] = guide.work(resting, 0)
    switch = bills[2]-bills[1]+bills[4]-bills[3]
    records = []
    for j, cell in enumerate(HOMES):
        vel = (cuts[j, 1]-cuts[j, 0])*np.array([-2.5, 2.5])
        records.append(dict(pair=waves.PATH[2*cell:2*cell+2], cut=cuts[j].tolist(),
                            velocity=vel.tolist(), field_exchange=local[j].tolist(),
                            excess=float(2.5*gap*(taps[cell, 1]-taps[cell, 0]))))
    return dict(pitch=k, sign=sign, marked=marked, predicted=forecast, receivers=records,
                source=float(cost), switch=switch.tolist(), bills=bills.tolist(),
                stores=taps.tolist(), deposited=float(gap*sum(taps[:, 1])))


def neutral(guide):
    """Right-going zero-pitch slope from a neutral release on the same path."""
    p, _ = guide.contact()
    a = np.array([[sqrt(1-p), 1j*sqrt(p)], [1j*sqrt(p), sqrt(1-p)]])
    r = np.diag([0., 1.])
    _, rays = np.linalg.eigh(a.conj().T @ r @ a-r)
    x = np.zeros(10, complex)
    x[guide.ix] = np.kron([1, -1, 1, -1, 1], rays[:, 1])/sqrt(5)
    y, z = (guide.visit(n, x) for n in (1, 2))
    return [currents(guide, y, z, cell).tolist() for cell in HOMES]


def build(links, f, gain=1.):
    sector, ix, _ = waves.short.alternating(links, f, waves.PATH)
    return Guide(sector, ix, gain)


def run():
    links = waves.wiring(False)
    data = []
    for field, gain in ((-1, 1.), (0, 1.), (-2, 1.), (-1, .75)):
        guide = build(links, field, gain)
        samples = [episode(guide, k, sign) for k in PITCHES for sign in (1, -1)]
        marked = episode(guide, 0., 1, True)
        data.append(dict(field=field, gain=gain, contact=guide.contact(),
                         prices=guide.meter()[0].tolist(), samples=samples, marked=marked))
    return dict(manifest_sha256=waves.step.PIN, archive_sha256=waves.step.DIGEST,
                holders=waves.PATH, neutral=neutral(build(links, None)), cases=data)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
