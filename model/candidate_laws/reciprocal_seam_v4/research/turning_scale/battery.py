"""One neutral tag, two usable transitions and a reversible charged connector."""

from itertools import combinations
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ..two_lane import counts, reader
from . import frame, meter

TAG = Sector([(0, 1), (1, 2)], {0: 2, 1: 1, 2: 1}, (0, 0))
PATH = TAG.hamiltonian/2
MODES = (np.ones(3)/sqrt(3), np.array([1., 0., -1.])/sqrt(2),
         np.array([1., -2., 1.])/sqrt(6))
WEDGE = np.stack([(np.kron(x, y)-np.kron(y, x))/sqrt(2)
                  for x, y in combinations(frame.I, 2)], axis=1)


def two(h):
    return WEDGE.T @ (np.kron(h, frame.I)+np.kron(frame.I, h)) @ WEDGE


def blank():
    return sqrt(2)*WEDGE.T @ np.kron(frame.port(1), frame.port(1, 1))


def promoted():
    return two(frame.B) @ blank()/sqrt(2)


def acceptance(filled, case):
    if case != "pair":
        return meter.events(filled, case)
    basis = np.column_stack([frame.port(k, j) for k in (0, 1) for j in (0, 1)])
    x = basis.conj().T @ filled[0] @ basis
    # Inclusion-exclusion for occupation word 0011 on the collected rest modes.
    x[:2] = frame.I[:2]-x[:2]
    return float(np.linalg.det(x).real)


def levels(case, tail, fee):
    """Use the route generators on the selected subspace. A fee tests a common excitation price."""
    h = frame.block(meter.REST)+tail*frame.I
    if case == "pair":
        a, b = blank(), promoted()
        return two(h)+2*fee*np.outer(b, b.conj()), a, b
    s = np.vdot(frame.DONOR, frame.store() @ frame.DONOR).real
    a, b = meter.ports(case).T
    if case == "add":
        a, b = b, a
    z = np.zeros((5, 5), complex)
    z[:4, :4], z[4, 4] = h, s
    return z+fee*np.outer(b, b.conj()), a, b


def operators(case, rung, *, tail=0., fee=0.):
    if rung not in (0, 1):
        raise ValueError("Unknown battery transition")
    h, a, b = levels(case, tail, fee)
    high, low = MODES[rung+1], MODES[rung]
    x, y = np.kron(a, high), np.kron(b, low)
    free = np.kron(h, np.eye(3))+np.kron(np.eye(len(h)), PATH)
    contact = RATE*np.outer(x-y, (x-y).conj())
    return free, contact, x, y


def sample(filled, case, rung, rng, **controls):
    h, k, x, y = operators(case, rung, **controls)
    eligible = acceptance(filled, case)
    u = expm(-2j*(h+k))
    z = u @ x
    # Refusals bypass the connector and retain the high mode.
    def meters(v):
        a = v.reshape(-1, 3)
        tags = []
        for i in (0, 1):
            port = (np.eye(3)[i]-np.eye(3)[i+1])/sqrt(2)
            p = np.linalg.norm(a @ port)**2
            q = abs(MODES[rung+1] @ port)**2
            tags.append(counts.draw(rng, eligible*p+(1-eligible)*q))
        switch = counts.draw(rng, eligible*abs(np.vdot(x-y, v))**2/2)
        return dict(tag=tags, switch=switch)

    return dict(before=meters(x), after=meters(z),
                sent=counts.draw(rng, eligible*abs(np.vdot(y, z))**2),
                reset=counts.draw(rng, eligible*abs(np.vdot(x, u @ z))**2))


def account(gain, before, after, sent, reset):
    def delta(a, b):
        return counts.difference(counts.bounds(a), counts.bounds(b))
    drop = reader.plus(*(delta(i, j) for i, j in zip(before["tag"], after["tag"], strict=True)))
    power = reader.times(gain, drop)
    switching = reader.times(gain, [2*x for x in delta(before["switch"], after["switch"])])
    return dict(drop=power, switching=switching, fraction=counts.bounds(sent),
                price=counts.ratio(reader.plus(power, switching), counts.bounds(sent)),
                reset=counts.bounds(reset))


def exposure(filled):
    rng = np.random.default_rng(1783)
    records, out = {}, {}
    for case in meter.CASES:
        calibration = counts.calibrate(rng)
        gain = counts.scales(**calibration)["gain"]
        rung = int(case == "pair")
        bank = dict(matched=sample(filled, case, rung, rng),
                    swapped=sample(filled, case, 1-rung, rng),
                    tail=sample(filled, case, rung, rng, tail=frame.Q**2/PHASE_DENOMINATOR),
                    fee=sample(filled, case, rung, rng, fee=1/PHASE_DENOMINATOR))
        records[case] = dict(calibration=calibration, bank=bank)
        out[case] = {k: account(gain, **v) for k, v in bank.items()}
    return records, out


def angular(filled):
    """Compare two signed axes without selecting a preparation line."""
    rng = np.random.default_rng(1787)
    h, k, x, _ = operators("pair", 1)
    y = (expm(-2j*(h+k)) @ x).reshape(6, 3)
    rho = acceptance(filled, "pair")*y @ y.conj().T
    up = np.column_stack([frame.port(0, j) for j in (0, 1)])
    high = up @ up.conj().T
    low = frame.I-high
    # Copy only the line on the positive band. Retain the null outcome.
    p, q = (two(np.outer(v, v.conj())) for v in up.T)
    projectors = [(np.eye(6)-p) @ (np.eye(6)-q), p @ (np.eye(6)-q),
                  q @ (np.eye(6)-p), p @ q]
    copied = sum(a @ rho @ a.conj().T for a in projectors)
    out = []
    for state in (rho, copied):
        readings = []
        for i, a in enumerate(frame.RIGHT):
            for j, b in enumerate(frame.RIGHT):
                hits = []
                for s in (-1, 1):
                    for t in (-1, 1):
                        u = two(high @ (frame.I+s*1j*a)/2)
                        v = two(low @ (frame.I+t*1j*b)/2)
                        hits.append(counts.draw(rng, np.trace(state @ u @ v).real))
                readings.append(dict(axes=[i, j], hits=hits))
        out.append(readings)
    return out
