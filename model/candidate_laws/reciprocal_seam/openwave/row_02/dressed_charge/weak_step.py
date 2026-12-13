"""A charge and its private reference move together under two alternating comparisons."""

from functools import cache
import json
from math import asin, cos, log, log1p, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import weak_hopping as hop, weak_rail as rail

c = rail.c
OUT = Path(__file__).with_suffix(".json")
SEED = 79044661258281
TRIALS = 2**46
PAIRS = 2**29
LOG = log(2048/.01)


@cache
def opening():
    """Single port contractions in the charged four and one oriented blank."""
    _, m, before = rail.channel()
    least = np.linalg.eigvalsh(m.T @ m)[0]
    q = m @ before/sqrt(least)
    basis = c.line_basis(1)
    adjacency = c.angular.w.ob.marker.geometry()[0]
    _, u = np.linalg.eigh(adjacency)
    slow = u[:, 8:11] @ u[:, 8:11].T
    frame = np.column_stack([np.ones(12), slow[:, rail.PORTS]])
    blank = np.linalg.det(frame[c.TRIPLES])
    blank /= np.linalg.norm(blank)
    active, idle, weights = [], [], []
    for direction, port in enumerate(rail.PORTS):
        # The same inventory at each site forces equal labels on a stay.
        colour = np.any(c.WORDS[:, :3] == port, axis=1)
        lower = c.WORDS[:, 3] == port
        left = ~(colour | lower)
        p = np.sum(blank[colour[::9]]**2)
        same = colour*p/3 + left*(1-p)*(1+7*8)/(8*9)
        stay = basis.T @ (same[:, None]*basis)
        # Only L against a vacancy gives the measured inventory change.
        packet = np.repeat(blank, 9)*lower*sqrt(8/9)
        v = basis.T @ packet
        w = v @ v
        a, b = q[:, direction], q[:, 1-direction]
        d, e = a @ stay @ a, b @ stay @ b
        assert np.linalg.norm(v-sqrt(w)*a) < 1e-12
        assert np.linalg.norm(stay @ a-d*a)+np.linalg.norm(stay @ b-e*b) < 1e-12
        active.append(d)
        idle.append(e)
        weights.append(w)
    assert max(map(np.ptp, (active, idle, weights))) < 1e-12
    d, e, w = active[0], idle[0], weights[0]
    assert 0 < e < d-w < d+w < 1
    return q, float(least), float(d), float(e), float(w)


def factor(value, t, n):
    """Raise cos(x)+i value sin(x) without losing its small refusal probability."""
    x = t/(4*n)
    log_radius = .5*log1p(-(1-value**2)*sin(x)**2)
    return np.exp(n*(log_radius+1j*np.arctan2(value*sin(x), cos(x))))


def step(t, n=PAIRS, control="matched"):
    """Projected finite pulse product in the even and odd location channels."""
    _, _, d, e, w = opening()
    assert n > 0
    even = factor(d+w, t, n)
    odd = factor(d-w, t, n)
    base = factor(e, t, n)
    if control == "matched":
        return np.array([base*even, base*odd])
    if control == "repeated":
        return np.array([even**2, odd**2])
    if control == "idle":
        return np.array([base**2, base**2])
    if control == "changed":
        # Multiply the swap by the parity of the signed electric increment.
        return np.array([base*odd, base*even])
    raise ValueError(control)


def radius(n):
    return sqrt(LOG/(2*n))+1e-8


def counts(rng, n, prob):
    count = int(rng.binomial(n, prob))
    f = count/n
    return count, (f-radius(n), f+radius(n))


def clock(rng, t):
    # Subdivide into 1024 groups. An independent neutral dimer times one group.
    group = 1024
    n, (lo, hi) = counts(rng, TRIALS, .5+.5*sin(t/group))
    return n, (group*asin(2*lo-1), group*asin(2*hi-1))


def output(t, channel, control="matched"):
    even, odd = step(t, control=control)
    keep = (abs(even)**2+abs(odd)**2)/2
    if channel == "arrive":
        yes = abs(even-odd)**2/4
    elif channel == "phase":
        # Y+ on location from the localized input.
        yes = keep/2+(even*odd.conjugate()).imag/2
    elif channel in ("plus", "minus"):
        # Symmetric launch, pi/6 phase on B with either sign, B population.
        sign = 1 if channel == "plus" else -1
        a, b = (even+odd)/2, (even-odd)/2
        yes = abs(b+a*np.exp(sign*1j*pi/6))**2/2
        keep = abs(a+b*np.exp(sign*1j*pi/6))**2/2+yes
    else:
        raise ValueError(channel)
    return float(yes), float(keep-yes), float(1-keep)


def bank(rng, t, channel, control="matched"):
    n = int(rng.binomial(TRIALS, round(opening()[1], 12)))
    # Round only the simulated bin probabilities for reproducible counting.
    yes, no, refused = map(int, rng.multinomial(n, np.round(output(t, channel, control), 11)))
    return dict(launch=n, yes=yes, no=no, refused=refused)


def read(row):
    p = row["yes"]/row["launch"]
    error = radius(row["launch"])
    return p-error, p+error


def loss(t):
    return t*t/(16*PAIRS)+5e-11*t


def fit(interval, time):
    lo, hi = time
    lower, upper = interval
    assert 0 < lower < upper < 1 and 0 < lo < hi
    return asin(lower)/(2*hi), asin(upper)/(2*lo)


def limits(interval):
    return [int(np.floor(interval[0]*1e9))/1e9, int(np.ceil(interval[1]*1e9))/1e9]


def arrival_signs(rng, n, marked):
    """Use a fresh random basis at R and the corresponding current product at B."""
    q = opening()[0]
    z, x = rail.spin()
    basis = (x, -1j*z@x, z)
    expected = (1, -1, 1)
    rows = rng.multinomial(n, [1/3]*3)
    wrong = []
    for count, a, b, sign in zip(rows, (rail.X, -1j*rail.Z@rail.X, rail.Z),
                                 basis, expected, strict=True):
        if marked:
            a = np.diag(a.diagonal())
        corr = np.sum(a*(q.T @ b @ q)).real/2
        p = (1-sign*corr)/2
        assert -1e-11 <= p <= 1
        wrong.append(int(rng.binomial(count, max(0., round(float(p), 10)))))
    # Failure on the desired Bell pair is half the sum of the three sign errors.
    lower = 1-sum(wrong/rows+np.array(list(map(radius, rows))))/2
    return dict(pairs=rows.tolist(), wrong=wrong, fidelity=int(np.floor(lower*1e8))/1e8)


def audit(rng):
    # Three durations fixed independently of any measured gap.
    phases, t = clock(rng, 64)
    phase = bank(rng, 64, "phase")
    lo, hi = read(phase)
    gap = fit((2*lo-1-4*loss(t[1]), 2*hi-1+4*loss(t[1])), t)
    kicks, u = clock(rng, 32)
    plus, minus = [bank(rng, 32, s) for s in ("plus", "minus")]
    a, b = read(plus)
    d, e = read(minus)
    response = fit((2*(a-e)-8*loss(u[1]), 2*(b-d)+8*loss(u[1])), u)
    ticks, w = clock(rng, 400)
    # Predict a lower arrival frequency without using any arrival counts.
    theta = w[0]*gap[0], w[1]*gap[1]
    assert 0 < theta[0] < theta[1] < pi
    bound = (min(map(sin, theta))-loss(w[1]))**2
    arrival = bank(rng, 400, "arrive")
    control = {s: bank(rng, 64, "phase", s) for s in ("repeated", "idle", "changed")}
    marked = bank(rng, 400, "arrive")
    signs = arrival_signs(rng, arrival["yes"], False)
    copy = arrival_signs(rng, marked["yes"], True)
    return dict(dimer=[phases, kicks, ticks], time=list(map(limits, (t, u, w))),
                signs=signs, marked=marked, copy=copy,
                phase=phase, plus=plus, minus=minus, controls=control, arrival=arrival,
                phase_rate=limits(gap), response_rate=limits(response),
                inverse_response=limits((1/response[1], 1/response[0])),
                prediction=int(np.floor(bound*1e8))/1e8, measured=limits(read(arrival)))


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    source = hop.source()
    rng = np.random.default_rng(SEED)
    return dict(source=source, seed=SEED, trials=TRIALS, pairs=PAIRS,
                swap=[round(x, 12) for x in opening()[2:]], readings=audit(rng),
                scope="Two-location response in exchange and contact units under repeated selection.",
                electron_mass=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
