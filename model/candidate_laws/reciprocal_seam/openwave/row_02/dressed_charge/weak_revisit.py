"""An energy difference from two visits to a fixed contact and two local calibrations."""

from functools import cache
import json
from math import asin, ceil, floor, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import weak_hopping as hop, weak_inventory as inv

c = inv.c
OUT = Path(__file__).with_suffix(".json")
SEED = 79044661258301
N = 2**52
LOG = log(2048/.01)
SHORT = .1
LONG = 5.


@cache
def states():
    """The difference rail and a specified neutral orbital at A. Copy the charts at B."""
    lower = inv.next_line()
    m = inv.instrument(phase=True)[0] @ np.array([1., -1.])/sqrt(2)
    p = float(m @ m)
    packet = lower @ m/sqrt(p)
    assert np.linalg.norm(packet-packet[inv.SWAP]) < 1e-12
    assert np.linalg.norm(packet.reshape(-1, 8).sum(axis=1)) < 1e-12
    adjacency = c.angular.w.ob.marker.geometry()[0]
    _, u = np.linalg.eigh(adjacency)
    slow = u[:, 8:11] @ u[:, 8:11].T
    frame = np.column_stack([np.ones(12), slow[:, [4, hop.A]]])
    b = np.linalg.det(frame[c.TRIPLES])
    b /= np.linalg.norm(b)
    # Use a proper turn at B carrying the first mouth onto the second.
    turn = next(p for p in c.angular.actions()[0] if p[hop.A] == hop.B)
    return p, packet, b, turn


@cache
def calibration():
    """Remove L at the mouth, propagate RGB,D, and finish with D at the mouth."""
    _, packet, b, _ = states()
    good = ~(c.WORDS == hop.A).any(axis=1)
    where = np.column_stack([c.WORDS[good], np.full(good.sum(), hop.A)]) @ inv.KEY
    v = np.zeros(len(c.WORDS))
    v[good] = packet[inv.INDEX[where]]
    a = np.repeat(b, 9)*(c.WORDS[:, 3] == hop.A)
    return v, a


@cache
def tone(t):
    v, a = calibration()
    return complex(a @ expm_multiply((-1j*t/2)*c.chamber()[0], v))


@cache
def prices():
    # Simulator only. The reader fits the gap from the fields in each bank.
    packet = states()[1]
    h = inv.chamber()[2][0]
    return float(packet @ (h @ packet)/2), 5-sqrt(5)


def history(t, setting, gain=1.):
    """Amplitude and price paid in the remaining time on the comparison arm."""
    k, b = prices()
    f = tone(t*gain)
    if setting == "pair":
        return 2*f*f/3, gain*(k+b)
    if setting in ("remove", "insert"):
        return f/3, gain*b
    raise ValueError(setting)


def compare(rng, delay, setting, gain, copy=False):
    a, e = history(1., setting, gain)
    b = history(1.+delay, setting, gain)[0]
    a *= np.exp(-1j*e*delay)
    both = abs(a)**2+abs(b)**2
    contrast = 0j if copy else 2*a.conjugate()*b/both
    bank = []
    for mean in (contrast.real, contrast.imag):
        starts = int(rng.binomial(N, round(states()[0], 12)))
        accepted = int(rng.binomial(starts, round(both/2, 13)))
        positive = int(rng.binomial(accepted, round((1+mean)/2, 11)))
        bank.append([N-starts, starts-accepted, accepted-positive, positive])
    return bank


def read_angle(rows):
    if len(rows) != 2:
        raise ValueError("Both X and Y sign banks are required")
    point, widths = [], []
    for misses, other, negative, positive in rows:
        if any(type(n) is not int for n in (misses, other, negative, positive)):
            raise ValueError("Sign counts must be integers")
        n = positive+negative
        if n <= 0 or min(misses, other, negative, positive) < 0 or n+misses+other != N:
            raise ValueError("Incomplete signs")
        point.append((positive-negative)/n)
        widths.append(sqrt(2*LOG/n)+1e-9)
    z = complex(*point)
    error = np.linalg.norm(widths)
    if abs(z) <= error:
        raise ValueError("Unresolved interference")
    return float(np.angle(z)), asin(error/abs(z))


def clock(rng, delay):
    # The long comparison repeats one hundred equal dimer intervals.
    return int(rng.binomial(N, .5+.5*sin(delay/100)))


def scan(rng, gain=1., copy=False):
    return [dict(clock=clock(rng, delay),
                 **{s: compare(rng, delay, s, gain, copy) for s in ("remove", "insert", "pair")})
            for delay in (SHORT, LONG)]


def interval(lo, hi):
    return [floor(lo*1e8)/1e8, ceil(hi*1e8)/1e8]


def decode(banks):
    """Intersect all allowed aliases with the full interval of a 30-edge difference."""
    if not banks:
        raise ValueError("No clock comparisons")
    lo, hi = -30., 30.
    readings = []
    for bank in banks:
        count = bank["clock"]
        if type(count) is not int or not 0 <= count <= N:
            raise ValueError("Invalid dimer count")
        y = 2*count/N-1
        radius = sqrt(2*LOG/N)+1e-9
        if not radius < y < 1-radius:
            raise ValueError("Unresolved dimer")
        t0, t1 = [100*asin(y+r) for r in (-radius, radius)]
        u, v, w = [read_angle(bank[k]) for k in ("pair", "remove", "insert")]
        centre = u[0]-v[0]-w[0]
        error = u[1]+v[1]+w[1]
        lower = min(lo*t0, lo*t1)
        upper = max(hi*t0, hi*t1)
        first = ceil((lower-centre-error)/(2*pi))
        last = floor((upper-centre+error)/(2*pi))
        if first != last:
            raise ValueError("No unique phase branch")
        edges = [(centre+2*pi*first+x)/t for x in (-error, error) for t in (t0, t1)]
        lo, hi = max(lo, min(edges)), min(hi, max(edges))
        if not lo < hi:
            raise ValueError("Incompatible clocks")
        readings.append(dict(delay=interval(t0, t1), gap=interval(lo, hi)))
    return readings


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rng = np.random.default_rng(SEED)
    common = scan(rng)
    half = scan(rng, .5)
    copied = scan(rng, copy=True)
    return dict(seed=SEED, source=hop.source(), trials=N, turn=states()[3].tolist(),
                common=common, half=half, copied=copied, full_rate=decode(common),
                half_rate=decode(half), electron_mass=None,
                scope="Exchange difference above the specified neutral ground on the parked field.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
