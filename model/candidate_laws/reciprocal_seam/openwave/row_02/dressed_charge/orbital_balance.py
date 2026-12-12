"""An ordinary exchange chamber with one stored upper and a delivered lower."""
from functools import cache
from itertools import permutations
import cmath
import json
from math import acos, asin, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import marker_turn as marker, vacancy_ladder as ladder

WORDS = tuple(permutations(range(12), 2))
UNIT = np.eye(len(WORDS), dtype=int)
SHOTS = 2**38
RADIUS = sqrt(log(8192/.01)/(2*SHOTS)) + 1e-9


def lift(p):
    """Action on the ordered pair of occupied ports."""
    return np.array([WORDS.index((p[i], p[j])) for i, j in WORDS])


def character(p):
    fixed = np.count_nonzero(p == np.arange(12))
    if fixed == 12:
        return 4
    if fixed == 2:
        return -1
    return 0 if np.array_equal(p[p], np.arange(12)) else 1


@cache
def chamber():
    adj, chart, _ = marker.geometry()
    rotations = chart[::2]
    opposite = (np.eye(12, dtype=int)+adj+adj@adj).argmin(axis=1)
    reverse = [WORDS.index((j, i)) for i, j in WORDS]
    # H2 = twice the sum of odd exchange projectors.
    h2 = np.zeros_like(UNIT)
    for x, y in marker.frame_turns.CELL_SEAMS:
        p = np.arange(12)
        p[x], p[y] = y, x
        h2 += UNIT-UNIT[lift(p)]
    # Sixty times the joint projector. Inverting the group elements in
    # the sum makes no difference because the character is real.
    summed = sum(character(p)*UNIT[lift(p)] for p in rotations)
    even = summed+summed[lift(opposite)]
    return h2, even+even[reverse], opposite


def reference(x):
    """Difference basis in the even, zero-sum subspace avoiding x."""
    adj = marker.geometry()[0]
    opposite = chamber()[2]
    y = np.flatnonzero(adj[x])
    pairs = (np.eye(12, dtype=int)+np.eye(12, dtype=int)[opposite])[:, y]
    return pairs[:, 1:]-pairs[:, :1]


def insert(x, u):
    if np.any(u[x]):
        raise ValueError("Occupied receiving port")
    return np.array([u[j]*(i == x) for i, j in WORDS])


def prepare(x):
    """Return a real sharp-axis difference and the full accepted charged column."""
    neutral = reference(x)[:, 0]/2
    state = chamber()[1]@insert(x, neutral)/60
    return neutral, state/np.linalg.norm(state)


@cache
def axes():
    rays = np.array(marker.frame_turns.identity.oriented_cell_frames()[0].evalf(), float).T
    rays /= np.linalg.norm(rays, axis=1, keepdims=True)
    adj, chart, _ = marker.geometry()
    pivots = []
    for x, point in enumerate(rays):
        y = np.flatnonzero(adj[x])[0]
        step, = [p for p in chart[::2] if p[x] == x and adj[y, p[y]]
                 and np.cross(point, rays[y])@rays[p[y]] > 0]
        pivots.append(lift(step))
    return np.array(pivots)


def readout(x, modes, v):
    """Select a set of fifth-turn outcomes without marking the individual mode."""
    phase = np.exp(-2j*pi*np.outer(np.arange(5), modes)/5).sum(axis=1)/5
    p = axes()[x]
    out = np.zeros_like(v, dtype=complex)
    for c in phase:
        out += c*v
        v = v[np.argsort(p)]
    return out


def bearings(x, state):
    """Conditional plus rates after a signed reading at the gateway."""
    def compare(modes):
        v = readout(x, modes, state)
        weight = np.linalg.norm(v)**2
        if abs(weight-.5) > 1e-10:
            raise ArithmeticError("Biased real opening")
        return [float(np.linalg.norm(readout(y, modes, v))**2/weight) for y in range(12)]

    return compare([1, 3]), compare([1, 2])


def centre(m1, m2, radius):
    # For equal spacing about c the negative second central moment
    # has argument 2c as long as both lines contribute.
    z = m1*m1-m2
    dz = (2*abs(m1)+radius+1)*radius
    if dz >= abs(z):
        raise ValueError("Unresolved splitting")
    return cmath.phase(z)/2, asin(dz/abs(z))/2


def decode(readings, radius, field):
    """Short waits resolve the phase branch without the rate or the line values."""
    m0, short, half, m1, m2, _ = readings
    if abs(m0-1) > radius:
        raise ValueError("Check zero delay")
    a, da = centre(short, half, radius)
    # Degree bounds put both price-corrected lines in [-3,7]. Thus the
    # quarter-exposure centre lies in one period of the doubled angle.
    ref = (field+2)/4
    a += pi*round((ref-a)/pi)
    if abs(a-ref)+da >= pi/2 or (short*cmath.exp(-1j*a)).real-radius-da <= sqrt(.5):
        raise ValueError("Short clock cannot certify the full wait")
    c, dc = centre(m1, m2, radius)
    c += pi*round((4*a-c)/pi)
    if abs(c-4*a)+4*da+dc >= pi/2:
        raise ValueError("Ambiguous phase branch")
    cosine = (m1*cmath.exp(-1j*c)).real
    dr = radius+dc
    if abs(cosine)+dr >= 1:
        raise ValueError("Unresolved angle")
    small, large = acos(cosine+dr), acos(cosine-dr)
    return [[c-dc-large-field, c+dc-small-field],
            [c-dc+small-field, c+dc+large-field]]


@cache
def evolve(t):
    return expm(-.5j*t*chamber()[0])


def clock(rng, x, field, gain):
    u, state = prepare(x)
    readings = []
    history = []
    for t in (0, .25, .5, 1, 2, 3):
        evolved = evolve(t*gain)@state
        projection = np.vdot(evolved, insert(x, u))*cmath.exp(1j*t*(field-3*gain))
        counts = ladder.quadratures(rng, 0, abs(projection), cmath.phase(projection), SHOTS)
        z = complex(counts[2]-counts[0], counts[3]-counts[1])*sqrt(12)/SHOTS
        readings.append(z)
        history.append(counts)
    eps = 2*sqrt(24)*RADIUS
    lines = decode(readings, eps, field)
    # Recurrence for two unit phases, independent of weights.
    m1, m2, m3 = readings[-3:]
    z = m1**2-m2
    ratio = z/abs(z)
    total = m1+ratio*m1.conjugate()
    forecast = total*m2-ratio*m1
    # The normalized phase changes by at most twice the disk radius
    # divided by the observed modulus. Keep error on the test wait too.
    phase_error = 2*(2*abs(m1)+eps+1)*eps/abs(z)
    limit = (2*abs(m2)+4)*eps+phase_error*abs(m1.conjugate()*m2-m1)
    return dict(counts=history, energies=lines, zero_error=abs(readings[0]-1),
                third_error=abs(m3-forecast), third_bound=limit)


def return_map(x, y):
    """Move the entire chamber B to A by twelve transpositions over the gateway."""
    # The canonical port numbers are the agreed correspondence. Each internal
    # transposition can be routed along a path and back with its last edge omitted.
    def route(word):
        b, a = list(word), [0]*12
        flux = 3
        for k in range(12):
            b[k], b[x] = b[x], b[k]
            a[k], a[y] = a[y], a[k]
            swap = ladder.source.route.swap_term(a[y], b[x], flux)
            a[y], b[x], flux = swap.left, swap.right, swap.flux
            b[k], b[x] = b[x], b[k]
            a[k], a[y] = a[y], a[k]
        if any(b) or flux:
            raise ValueError("The bridge retained a record")
        return WORDS.index((a.index(5), a.index(4)))

    destinations = []
    for i, j in WORDS:
        word = [0]*12
        word[i], word[j] = 5, 4
        destinations.append(route(word))
    return np.argsort(destinations)


def factor_test(rng, x, y, sign):
    """Send either factor to A. Bound discrimination given only the lower."""
    h2, p, _ = chamber()
    # Resolve both energies after the frequency-blind selection. Prepare
    # the receiver from a uniform mixture of the four neutral inputs.
    selected = (p+sign*(h2-10*UNIT)@p/sqrt(2))/120
    v = np.linalg.qr(reference(x))[0]
    opening = selected@insert(x, v)
    keep = np.linalg.norm(opening)**2/4
    src = opening/sqrt(keep)
    target = evolve(1)[return_map(x, y)]
    results = {}
    for label, bins in (("slow", [1, 3]), ("fast", [1, 2])):
        banks, single = [], []
        for axis in range(12):
            plus = readout(axis, bins, src)
            minus = src-plus
            # Keep both signs. A independently reads the same axis.
            rate = (np.linalg.norm(readout(axis, bins, target@plus))**2
                    + np.linalg.norm(readout(axis, bins, target@minus)-target@minus)**2)/4
            if abs(rate-1) > 1e-10:
                raise ArithmeticError("Lost orientation")
            # Offer the second observer the entire position state of L.
            # Tracing U is more permissive than a sharp location detector.
            difference = (plus@plus.conj().T-minus@minus.conj().T)/2
            marginal = np.zeros((12, 12), dtype=complex)
            for u in range(12):
                ports = [i for i in range(12) if i != u]
                ids = [WORDS.index((i, u)) for i in ports]
                marginal[np.ix_(ports, ports)] += difference[np.ix_(ids, ids)]
            single.append(.5+np.abs(np.linalg.eigvalsh(marginal)).sum()/4)
            # Copy all positions at B before sending. With an imaginary
            # sign operator, every surviving sharp word loses the sign.
            test = readout(axis, bins, target)
            recorded = (np.sum(abs(test)**2*np.sum(abs(plus)**2, axis=1))
                        + np.sum(abs(target-test)**2*np.sum(abs(minus)**2, axis=1)))/4
            banks.append([int(rng.binomial(SHOTS, min(rate, 1.))),
                          int(rng.binomial(SHOTS, recorded))])
        results[label] = dict(best_lower=float(max(single)), banks=banks)
    return dict(keep=keep, **results)


def run():
    rng = np.random.default_rng(79044661258)
    banks = {}
    for key, (_, slot, ports) in ladder.source.RECEIVERS.items():
        field = ladder.prepare(key)
        x = ports[slot]
        _, state = prepare(x)
        slow, fast = bearings(x, state)
        trials = 2**30
        upper = int(rng.binomial(trials, .5))
        selected = int(rng.binomial(upper, 1/12))
        banks[key] = dict(port=x, trials=trials, upper=upper, selected=selected,
                          slow=rng.binomial(SHOTS, np.clip(slow, 0, 1)).tolist(),
                          fast=rng.binomial(SHOTS, np.clip(fast, 0, 1)).tolist(),
                          ordinary=clock(rng, x, field, 1), half=clock(rng, x, field, .5))
    key = ladder.source.route.LEAD
    # At 1553752664--1553752667 the verified A and B ports are 8 and 10.
    banks[key]["return"] = [factor_test(rng, banks[key]["port"], 8, sign) for sign in (-1, 1)]
    return banks


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
