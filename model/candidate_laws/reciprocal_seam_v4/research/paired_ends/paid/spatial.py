"""An untwisted Fourier transfer, with the travelling v4 colour signal for calibration."""

import argparse
import json
from math import acos, pi, sqrt

import numpy as np
from scipy.linalg import block_diag

from .. import guide
from . import detector as d, read, source

SLOPE = 1/(2*sqrt(2))


def colour(q, sweeps):
    """Two v4 contacts per sweep, one marked colour on a uniform background."""
    x = np.array([[0, 1], [1, 0]])

    def step(k):
        a = (1+np.exp(-2j*guide.RATE))/2
        b = 1-a
        across = np.array([[0, np.exp(-1j*k)], [np.exp(1j*k), 0]])
        f = (a*np.eye(2)+b*across) @ (a*np.eye(2)+b*x)
        return np.linalg.matrix_power(f, sweeps)

    relative = step(pi).conj().T @ step(pi-q)
    return (1+np.trace(relative).real/2)/2


def ruler(record, wait):
    p, e = read.frequency(record)
    if not .5+e < p < 1-e:
        raise read.Unresolved("Colour front unresolved")
    # The difference between the two lattice dispersions at the same slope.
    allowance = wait*(pi/(4*wait))**3
    return (acos(2*(p+e)-1)-allowance, acos(2*(p-e)-1)+allowance)


def spatial(n, k, speed):
    """Vary the coefficient of the three spatial hops only."""
    h = guide.matrix(n, k)
    correction = (speed-guide.RATE/2)*np.kron(
        np.eye(n), np.tensordot(np.sin(k), guide.SPIN, axes=1))
    return h+block_diag(correction, -correction)


def ports(n, side):
    t = np.eye(n)-2*np.eye(n, k=-1)
    w = np.linalg.svd(t)[0][:, -1]
    return np.kron(np.r_[w, side*w[::-1]]/sqrt(2), np.eye(2))


def propagate(n, side, speed):
    """Two momentum blocks of one filled periodic array. No change during release."""
    wait = 2**n
    q = 2*pi/(8*wait)
    rest = guide.matrix(n)
    size = len(rest)
    ident = np.eye(size)
    split = np.kron(np.array([[1., 1.], [1., -1.]])/sqrt(2), ident)
    swap = np.kron(np.array([[0., 1.], [1., 0.]]), ident)
    injection = ports(n, side)[0]
    up, down = ports(n, -side)
    taps = (down, (up+down)/sqrt(2), (up+1j*down)/sqrt(2))
    result = dict(arms=np.zeros((2, 2, 4)), direct=np.zeros((2, 2)), spin=np.zeros((2, 3)))
    if n == 8:
        result["position"] = np.empty((2, 2, 4))
    bills = []

    def filled(h):
        columns = np.linalg.eigh(h)[1][:, :size//2]
        return columns @ columns.conj().T

    def turn(unitary, density):
        return unitary @ density @ unitary.conj().T

    vacuum = filled(rest)
    for ticks in (1, 2, 3):
        k = q*np.array([ticks == 3, ticks == 3, 1])
        other = spatial(n, k, speed)
        background = filled(other)
        free = block_diag(rest, other)
        eig, vec = np.linalg.eigh(free)
        advance = (vec*np.exp(-1j*wait*ticks*eig)) @ vec.conj().T

        def energy(density):
            return float(np.einsum("ij,ji", free, density).real)

        for flag in (0, 1):
            initial = block_diag(vacuum+flag*side*np.outer(injection, injection), background)
            prepared = turn(swap, initial)
            after = turn(advance, prepared)
            output = after[size:, size:]
            bill = dict(ticks=ticks, loaded=bool(flag), swap=energy(prepared-initial))
            bills.append(bill)
            if ticks == 3:
                result["spin"][flag] = [np.vdot(v, output @ v).real for v in taps]
                continue
            result["direct"][ticks-1, flag] = (injection @ output @ injection).real
            prepared = turn(split, initial)
            bill["split"] = energy(prepared-initial)
            bill["exit"] = []
            after = turn(advance, prepared)
            if n == 8:
                # Coherently select transverse momentum zero on each receiving
                # plane, then sample a uniform internal seat. L-2 spectator
                # momenta along z contribute (L-2)*size/2 to the trace.
                for j, phase in enumerate((1, 1j, -1, -1j)):
                    collect = np.hstack((ident, phase*ident))
                    local = np.trace(collect @ after @ collect.conj().T).real
                    result["position"][ticks-1, flag, j] = .5+(local-size)/(size*8*wait)
            for i, phase in enumerate(d.PHASES):
                collected = turn(split @ block_diag(ident, phase*ident), after)
                bill["exit"].append(energy(collected-after))
                output = collected[:size, :size]
                result["arms"][ticks-1, flag, i] = (injection @ output @ injection).real
    taps_y = result["spin"][:, 2]
    result["joint"] = coincidence(taps_y)
    result["swap_minus"] = exchange(taps_y, graded=True)
    result["plain_minus"] = exchange(taps_y, graded=False)
    return result, bills


def coincidence(probabilities):
    """Two independent releases meet at a balanced terminal comparison."""
    split = np.array([[1., 1.], [1., -1.]])/sqrt(2)
    return np.array([[np.linalg.det(split @ np.diag([a, b]) @ split.T)
                      for b in probabilities] for a in probabilities])


def exchange(probabilities, *, graded):
    """Interfere interchange against identity. Read control minus AND two hits."""
    move = np.array([[0., 1.], [1., 0.]])
    double = np.linalg.det(move) if graded else 1.
    swap = block_diag(1., move, double)
    minus = (np.eye(4)-swap)/2
    row = minus[-1]

    def rate(a, b):
        state = np.kron([1-a, a], [1-b, b])
        return (row*state) @ row

    return np.array([[rate(a, b) for b in probabilities] for a in probabilities])


def further(data, report):
    """Held comparisons. Only the axial price, colour clock and terminal counts enter."""
    target = np.square(report["predicted"][2])
    result = dict(expected=target)
    for name in ("joint", "swap_minus", "plain_minus"):
        p, e = read.frequency(data[name])
        if p.shape != (2, 2):
            raise ValueError("Missing two-port comparison")
        contrast = p[1, 1]+p[0, 0]-p[1, 0]-p[0, 1]
        interval = [contrast-e.sum(), contrast+e.sum()]
        result[name] = interval
        result[name+"_agrees"] = read.intersects(target, interval)
    if "position" not in data:
        return result
    p, e = read.frequency(data["position"])
    scale = 4*data["n"]*8*2**data["n"]
    delta = scale*data["side"]*(p[:, 1]-p[:, 0])
    err = scale*e.sum(axis=1)
    m, v = map(np.mean, (report["phase"], report["colour"]))
    dm, dv = (np.ptp(x)/2 for x in (report["phase"], report["colour"]))
    z = np.hypot(m, v)
    lag = np.arange(1, 3)[:, None]
    a = data["side"]*m
    g = np.exp(1j*a*lag)*(np.cos(z*lag)-1j*a*np.sin(z*lag)/z)
    predicted = 1+(g*np.array([1, 1j, -1, -1j])).real
    radius = lag*(2*dm+dv)+read.PAD
    result.update(position=delta, forecast=predicted, allowance=radius+err,
                  hits=int((abs(delta-predicted) <= radius+err).sum()))
    return result


def replay():
    rng = np.random.default_rng(4077605817)
    reports, tables = [], []

    def sample(rate):
        if not np.all((rate >= -1e-10) & (rate <= 1+1e-10)):
            raise ValueError("Invalid terminal probability")
        return np.stack((np.full(np.shape(rate), d.TRIALS, dtype=np.int64),
                         rng.binomial(d.TRIALS, np.clip(rate, 0, 1))), axis=-1)

    for n in (8, 16):
        wait = 2**n
        neutral = sample(colour(pi/(4*wait), wait//2))
        kinetic = ruler(neutral, wait)
        for side in (1, -1):
            for name, strength in (("original", guide.RATE/2), ("colour", SLOPE)):
                rates, bills = propagate(n, side, strength)
                data = {k: sample(v) for k, v in rates.items()}
                data.update(n=n, side=side, supply=sample(source.neutral_rate(n)))
                charge = side*guide.CHARGE_THIRDS[5]
                field = np.array([1., -1.])
                shifts = ((field+charge)**2-field**2)/guide.PHASE_DENOMINATOR
                data["cut"] = sample((1+np.sin(shifts))/2)
                report = dict(law=name, colour=kinetic, bills=bills,
                              **read.infer(data, travelling=kinetic))
                report.update(further(data, report))
                reports.append(report)
                tables.append(dict(law=name, colour=neutral, **data))
    return reports, tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    print(json.dumps(dict(summary=reports, records=data) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
