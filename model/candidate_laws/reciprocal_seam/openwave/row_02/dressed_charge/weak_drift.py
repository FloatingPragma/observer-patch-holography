"""An unfiltered impulse, two cut currents and a test for separated placements."""

from functools import cache
import json
from math import pi

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import weak_flight as f

SEED = f.SEED+1
BATCHES = 256
TIMES = (0, 1, 2, 4, 8, 12)
THETA = np.array([pi/4, pi/2, 3*pi/4, pi/6])
BRIDGE = f.p.BRIDGES[0]
SWAP = f.swap(*BRIDGE)
# B's mouth reports spectator, U, L. Only this contact changes the cut.
MOUTH = (f.WORDS[:, 0] == BRIDGE[1]).astype(int)+2*(f.WORDS[:, 1:] == BRIDGE[1]).any(axis=1)
SCORES = np.array([[0, 1, 1], [0, -1, 2]])/3
ORDERS = np.arange(1, 4)
SINE = np.sin(np.outer(ORDERS, THETA))
INVERT = SINE[:, :3]/2


@cache
def incident():
    return f.packet()


def pulse(theta):
    """Cancel the contact swap, keeping its contrast against a parked single."""
    return np.exp(-1j*(theta % (2*pi))*(15-f.SINGLES))


def launches(rng, probability):
    return int(rng.binomial(f.TRIALS, probability, size=BATCHES).sum())


def analyse(counts, scores=SCORES):
    """Rows are exchange signs. The columns count spectators, minority and majority."""
    c = np.asarray(counts)
    if (c.shape != (2, 3) or c.dtype.kind not in 'iu' or (c < 0).any()
            or np.any(c.sum(axis=1) <= 0) or np.any(c.sum(axis=1) > BATCHES*f.TRIALS)):
        raise ValueError("Check both exchange banks")
    n = c.sum(axis=1)
    means = (c/n[:, None])@scores.T
    value = (means[0]-means[1])/2
    error = sum(f.interval(0, k)[1] for k in n)*np.ptp(scores, axis=1)/2
    return value, error


def detector(rng, z, rate):
    """Independent banks. Allow incoherent components in separate columns."""
    rows = []
    for sign in (1, -1):
        p = abs(z+sign*1j*z[SWAP])**2/2
        mass = np.bincount(MOUTH, weights=p.reshape(len(MOUTH), -1).sum(axis=1))
        if abs(mass.sum()-1) > 1e-9:
            raise ValueError("Unnormalized launch")
        rows.append(rng.multinomial(launches(rng, rate), mass/mass.sum()).tolist())
    return rows


def bounds(x, e):
    return np.stack((x-e, x+e), axis=-1).tolist()


def infer(records):
    """Recover the odd harmonics from three pairs. Reserve the fourth pair."""
    if len(records) != 8:
        raise ValueError("Incomplete pulse settings")
    values, errors = map(np.array, zip(*(analyse(c) for c in records)))
    odd = (values[::2]-values[1::2])/2
    radius = (errors[::2]+errors[1::2])/2
    b = INVERT@odd[:3]
    e = abs(INVERT)@radius[:3]
    # Propagate the same counts once through each linear functional.
    slope = (ORDERS/3)@INVERT
    prediction = SINE[:, 3]@INVERT
    return dict(response=bounds(slope@odd[:3], abs(slope)@radius[:3]),
                harmonics=bounds(b, e),
                predicted=bounds(prediction@odd[:3], abs(prediction)@radius[:3]),
                held_out=bounds(odd[3], radius[3]))


def work(rng, rate):
    """Only the bridge changes its exchange price at the kick."""
    banks = []
    intervals = []
    for angle in [0., pi]:
        z = pulse(angle)*incident()
        n = launches(rng, rate)
        p = float(np.linalg.norm(z-z[SWAP])**2/4)
        k = int(rng.binomial(n, p))
        banks.append([n-k, k])
        intervals.append(f.interval(k/n, n))
    return dict(even_odd=banks,
                curvature=((np.array(intervals[1])-intervals[0][::-1])/18).tolist())


def raw_odd(k, blank=False):
    """Odd probability after phasing each unit of load, including all doubles."""
    if blank:
        # Ten doubles and twenty vacancies. The two ordered mismatches are equiprobable.
        return (20/87)*(1-np.cos(2*k))
    a, b = MOUTH[SWAP] != 0, MOUTH != 0
    phase = np.ones(len(a), dtype=complex)
    phase[~(a | b)] = 1-(6/13)*(1-np.cos(2*k))
    phase[a & ~b] = (2*np.exp(1j*k)+np.exp(-1j*k))/3
    phase[~a & b] = np.conj((2*np.exp(1j*k)+np.exp(-1j*k))/3)
    v = incident()
    return float((1-np.vdot(v, phase*v[SWAP]).real)/2)


def raw_balance(rng, rate):
    """Four exchange probabilities determine the raw work curvature."""
    costs = []
    for blank in [False, True]:
        rows = []
        values = []
        errors = []
        for k in (0., pi/2, -pi/2, pi):
            # Thin the blank bank to the same preparation rate.
            n = launches(rng, rate)
            odd = int(rng.binomial(n, raw_odd(k, blank)))
            rows.append([n-odd, odd])
            values.append(odd/n)
            errors.append(f.interval(0, n)[1])
        weights = np.array([-1.5, 1, 1, -.5])
        costs.append(dict(even_odd=rows, curvature=bounds(weights@values, abs(weights)@errors)))
    excess = np.array(costs[0]['curvature'])-costs[1]['curvature'][::-1]
    return dict(prepared=costs[0], blank=costs[1], excess=excess.tolist())


@cache
def run():
    rng = np.random.default_rng(SEED)
    rate = f.source()[0]
    z = incident()[:, None]*np.column_stack([pulse(t) for t in np.outer(THETA, [1, -1]).flat])
    h = f.generator()
    clock = 0
    rows = {}
    for t in TIMES:
        if t > clock:
            z = expm_multiply((-1j*(t-clock))*h, z)
        clock = t
        records = [detector(rng, col, rate) for col in z.T]
        rows[t] = dict(counts=records, **infer(records))
    return dict(seed=SEED, trials=BATCHES*f.TRIALS, launch_rate=rate,
                settings=THETA.tolist(), current=rows, bridge=work(rng, rate),
                total_load=raw_balance(rng, rate))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
