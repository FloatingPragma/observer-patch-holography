"""Read the energy released by one carrier into a neutral visitor and its store."""

from dataclasses import dataclass

import numpy as np

from .... import guide
from ... import spatial
from ...packet.bank import profile
from .. import ORIGIN, Q, T, bench
from .contact import flip_probability

GRID = 32768
REPEATS = 2**40
SEED = 4077605838
X, XX, Y, YY = (1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 2, 0)


@dataclass(frozen=True)
class Offer:
    location: int
    overlap: float
    admission: float
    debit: float
    total: float


def port(array, word, change):
    """Spectral weights of a single first-end aperture, with both spin states."""
    if change not in ("common", "slow"):
        raise ValueError("Unknown charged motion")
    p = array.phases(word)
    k = np.column_stack((np.tile(Q*np.array(word[:2]), (len(p), 1)), p))
    y = T*spatial.SLOPE*np.sin(k)
    if change == "slow":
        y[:, 2] *= .9
    d = 1+np.sum((1-np.cos(k))**2, axis=1)/2
    link = d[:, None, None]*np.eye(bench.DEPTH)-2*np.eye(bench.DEPTH, k=-1)
    lam, modes = np.linalg.eigh(link[:, :, ::-1])
    m = (T*guide.RATE*array.coupling/4)*lam
    e = np.hypot(m, np.linalg.norm(y, axis=1)[:, None])
    if np.min(e) <= abs(array.fee):
        raise ValueError("Fee outside the gap")
    sign = np.array([1., -1.])[:, None, None]
    base = modes[:, 0, :]**2/array.period
    tap = base*(1+sign*y[:, 2, None]/e)/2
    weight = (profile(bench.DEPTH) @ modes)**2/array.period
    fraction = (1+m/e)/2
    offers = {}
    for side in (-1, 1):
        loss = e+side*array.fee
        if np.min(np.minimum(abs(loss), abs(loss-1))) <= bench.WIDTH:
            raise ValueError("Gate bisects a line")
        row, col = np.nonzero((loss > 0) & (loss < 1))
        if len(row) != 1 or row[0] != 0:
            raise ValueError("No unique charge booking")
        i = col[0]
        if m[0, i] <= 0:
            raise ValueError("Opposite parity branch")
        debit = loss[0, i]
        acceptance = weight[0, i]*fraction[0, i]
        total = bench.accounts(weight, e, fraction, side*array.fee)[-1]
        idx = np.ravel_multi_index((int(side < 0), 0, i), tap.shape)
        energy = e[0, i]
        even = energy+m[0, i]
        up = base[0, i]*(even+side*y[0, 2])**2/(4*energy*even)
        down = base[0, i]*np.dot(y[0, :2], y[0, :2])/(4*energy*even)
        for spin, overlap in enumerate((up, down)):
            offers[side, spin] = Offer(idx, overlap, acceptance, debit, total)
    return (sign*e).ravel(), tap.ravel(), offers


def prepare(ports, loads):
    """Every requested change is on a different pitch or opposite rest parity."""
    if len(set((idx, side) for idx, side, spin in loads)) != len(loads):
        raise ValueError("Repeated load")
    if len(set(idx for idx, _, _ in loads)) < len(loads) and len(ports) != 1:
        raise ValueError("Only opposite rest parities can share this pitch")
    energy = np.concatenate([p[0] for p in ports])
    tap = np.concatenate([p[1] for p in ports])/len(ports)
    full = tap*(energy < 0)
    offers = []
    for idx, side, spin in loads:
        booking = ports[idx][2][side, spin]
        position = idx*len(ports[idx][0])+booking.location
        full[position] += side*booking.overlap/len(ports)
        offers.append(booking)
    if np.min(full) < -1e-14 or np.max(full-tap) > 1e-14:
        raise ValueError("Occupied weight exceeds aperture")
    full = np.clip(full, 0, tap)
    return energy, full, tap-full, offers


def outgoing(energy, full, empty):
    """Resolve all strictly negative target-work lines of the reflection."""
    hi = np.max(energy[full > 0])
    lo = np.min(energy[empty > 0])
    i = (energy > lo) & (full > 0)
    j = (energy < hi) & (empty > 0)
    delta = energy[i, None]-energy[j]
    probability = 4*full[i, None]*empty[j]
    return delta[delta > 0], probability[delta > 0]


def cdf(z):
    if z <= -bench.WIDTH:
        return 0.
    if z >= bench.WIDTH:
        return 1.
    x = z/bench.WIDTH
    return (1+x+np.sin(np.pi*x)/np.pi)/2


def histogram(energy, full, empty):
    bins = {}
    for gain, prob in zip(*outgoing(energy, full, empty), strict=True):
        if prob == 0:
            continue
        nearest = int(np.rint(gain*GRID))
        for k in range(max(nearest-1, 1), nearest+2):
            share = cdf((k+.5)/GRID-gain)-cdf((k-.5)/GRID-gain)
            if share > 0:
                bins[k] = bins.get(k, 0.)+share*prob
    return bins


def events(bins, rng):
    flip = flip_probability()
    keys = sorted(bins)
    weights = np.array([bins[k] for k in keys])
    # Zero and positive target work share the nonreturn outcome.
    counts = rng.multinomial(REPEATS, np.r_[flip*weights, flip*(1-weights.sum()), 1-flip])
    # Omit zero counts to keep the reader blind to unobserved support.
    detected = [[int(k), int(n)] for k, n in zip(keys, counts[:-2], strict=True) if n]
    return dict(returns=detected, nonreturn=int(counts[-2]), idle=int(counts[-1]))


def attempts(offers, rng, taps):
    failed = []
    needed = taps*REPEATS
    for offer in reversed(offers):
        if not .003 < offer.admission < 1:
            raise ValueError("Offer outside count range")
        rejected = int(rng.negative_binomial(needed, offer.admission))
        failed.append(rejected)
        needed += rejected
    # Expected costs per offer. The accepted cost includes the probability
    # of admission. Failed later bookings also spend the earlier offer.
    costs = [[o.admission*o.debit, o.total-o.admission*o.debit] for o in offers]
    return dict(refused=failed[::-1], offer_costs=costs)


def measure(ports, loads, rng):
    energy, full, empty, offers = prepare(ports, loads)
    flip = flip_probability()
    detected = events(histogram(energy, full, empty), rng)
    # Three additional independent banks, each with fresh offers.
    if np.ptp(energy) >= 512-bench.WIDTH:
        raise ValueError("Insufficient reserve")
    mean = 4*flip*(full.sum()*(empty @ energy)-empty.sum()*(full @ energy))
    prices = np.array([mean, -.5*flip, mean-.5*flip])
    balance = rng.binomial(REPEATS, (prices+2)/514)
    return dict(**detected, balance=balance.tolist(), **attempts(offers, rng, 4))


def records(array, change, side, rng):
    at_rest = port(array, ORIGIN, change)
    single = [at_rest]
    data = dict(blank=measure(single, [], rng),
                annihilation=measure(single, [(0, side, 0), (0, -side, 0)], rng))
    for label, word in zip(("x", "xx", "y", "yy"), (X, XX, Y, YY), strict=True):
        both = [at_rest, port(array, word, change)]
        moving = [(1, side, 0)]
        data[label] = measure(both, moving, rng)
        data[label+"_blocked"] = measure(both, moving+[(0, side, 0)], rng)
        data[label+"_other"] = measure(both, moving+[(0, side, 1)], rng)
        if word == XX:
            data["opposite"] = measure(both, moving+[(0, -side, 0)], rng)
    return data
