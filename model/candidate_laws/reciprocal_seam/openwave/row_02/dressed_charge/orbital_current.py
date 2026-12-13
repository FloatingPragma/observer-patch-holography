"""Reconstruct the two angular signs from thirty local exchange currents."""
from functools import cache
import json
from math import pi, sin, sqrt

import numpy as np

from . import orbital_balance as ob

EDGES = sorted(ob.marker.frame_turns.CELL_SEAMS)
WORD = np.array(ob.WORDS)
AXIS = 10
N = 2**38
RADIUS = sqrt(np.log(8192/.01)/(2*N))+1e-9


@cache
def frames():
    result = []
    for frame in ob.marker.frame_turns.identity.oriented_cell_frames():
        rays = np.array(frame.evalf(), float).T
        rays /= np.linalg.norm(rays, axis=1, keepdims=True)
        cross = np.array([np.cross(rays[i], rays[j]) for i, j in EDGES])
        result.append(rays@cross.T)
    return result


@cache
def exchanges():
    table = []
    for i, j in EDGES:
        p = np.arange(12)
        p[i], p[j] = j, i
        table.append(ob.lift(p))
    return np.array(table)


def line(sign):
    h2, p, _ = ob.chamber()
    return (p+sign*(h2-10*ob.UNIT)@p/sqrt(2))/120


def opening(sign, fast=False, axis=AXIS, outcome=1):
    p = line(sign)
    plus = ob.readout(axis, [1, 2] if fast else [1, 3], p)
    return (plus if outcome == 1 else p-plus)/2


def pulse(rho):
    """Probability of L at i after (I ± i S_ij)/sqrt(2) on each separate copy."""
    rates = []
    for (i, _), swap in zip(EDGES, exchanges(), strict=True):
        x = np.flatnonzero(WORD[:, 0] == i)
        y = swap[x]
        mean = (rho[x, x].real+rho[y, y].real).sum()/2
        diff = rho[x, y].imag.sum()
        rates.append([mean+diff, mean-diff])
    return np.array(rates)


def measure(rng, sign, fast):
    rho = opening(sign, fast)
    rates = pulse(rho)
    counts = rng.binomial(N, rates)
    current = (counts[:, 0]-counts[:, 1])/(2*N)
    readings = []
    for table in frames():
        row = table[AXIS]
        z = float(row@current)
        err = float(abs(row).sum()*RADIUS)
        readings.append([z-err, z+err])
    return dict(counts=counts.tolist(), response=readings)


def phase_stock(angle, shared):
    hemisphere = (np.eye(12)+ob.marker.geometry()[0])[AXIS]
    plate = hemisphere[WORD[:, 0]]
    if shared:
        plate += hemisphere[WORD[:, 1]]
    return np.exp(1j*angle*plate)


def odd_rates(rho):
    i = np.arange(132)
    return (1-rho[i, exchanges()].sum(axis=1).real)/2


def work(rng, sign, shared, theta=pi/3):
    """Every contact is read, and a matched neutral opening is scored separately."""
    p = line(sign)/4
    u = np.linalg.qr(ob.reference(AXIS))[0]
    mask = (np.eye(12)+ob.marker.geometry()[0])[AXIS]
    counts, neutral = [], []
    for a in (0, theta, -theta):
        plate = phase_stock(a, shared)
        rates = odd_rates(plate[:, None]*p*plate.conj())
        counts.append(rng.binomial(N, rates))
        v = np.exp(1j*a*mask*shared)[:, None]*u
        rates = [np.linalg.norm(v[i]-v[j])**2/8 for i, j in EDGES]
        neutral.append(rng.binomial(N, rates))

    def difference(bank):
        mean = np.sum(bank, axis=1)/N
        return float((mean[1]+mean[2])/2-mean[0])

    charged, empty = difference(counts), difference(neutral)
    return dict(odd=np.array(counts).tolist(), blank=np.array(neutral).tolist(),
                work=charged, reference=empty, excess=charged-empty,
                excess_error=float(4*len(EDGES)*RADIUS))


def impulse(rng, sign, theta=pi/3):
    """Use only L flags after opposite local exchanges across the ten cut edges."""
    mask = (np.eye(12)+ob.marker.geometry()[0])[AXIS]
    direction = np.array([mask[i]-mask[j] for i, j in EDGES])
    counts, estimates, survivors = [], [], []
    for a in (theta, -theta):
        plate = phase_stock(a, False)
        kicked = plate[:, None]*line(sign)*plate.conj()/4
        rates = pulse(kicked)
        bank = rng.binomial(N, rates)
        counts.append(bank.tolist())
        estimates.append(float(direction@(bank[:, 0]-bank[:, 1])/(2*N)))
        prob = np.trace(ob.chamber()[1]@kicked).real/60
        survivors.append(int(rng.binomial(N, prob)))
    slope = (estimates[0]-estimates[1])/(2*np.sin(theta))
    radius = np.sum(abs(direction))*RADIUS/abs(np.sin(theta))
    if abs(slope) <= radius:
        raise ArithmeticError("Unresolved inverse response")
    return dict(counts=counts, survival=survivors, slope=slope, radius=radius,
                inertia=[1/(slope+radius), 1/(slope-radius)])


def restore(x, column):
    """Measure the negative port x, reinsert a fixed letter there and decode.

    The remaining amplitudes are on U alone. Use two ordinary comparisons
    with supplied coherent feedback, never the incoming angle or line sign.
    """
    loc = WORD[:, 0] == x
    selected = sqrt(12)*column[loc]
    branch = np.zeros_like(column)
    branch[loc] = selected
    a = sqrt(12)*sin(pi/14)
    b = sqrt(1-a*a)
    p = ob.chamber()[1]/60
    # Reflect about P with the control in (a,b), then reflect about
    # the observed location with the control in (1,0).
    u, v = branch, np.zeros_like(column)
    for _ in range(3):
        q = p@(a*u+b*v)
        u, v = 2*a*q-u, 2*b*q-v
        u[loc] *= -1
    return a*u+b*v, b*u-a*v


def run():
    rng = np.random.default_rng(ob.ladder.source.route.LEAD+14)
    banks = {s: dict(slow=measure(rng, s, False), fast=measure(rng, s, True),
                     lower=work(rng, s, False), both=work(rng, s, True)) for s in (-1, 1)}
    for sign, bank in banks.items():
        bank["push"] = impulse(rng, sign)
    return banks


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
