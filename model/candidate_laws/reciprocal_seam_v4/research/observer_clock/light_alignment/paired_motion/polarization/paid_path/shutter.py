"""Measure the gap by the missing charge after two releases and a field wait."""

import numpy as np
from scipy.fft import dct

from .. import motion, supply, transport
from ..electric_turn import pulse
from .path import terminal

NODES = 1024
ROUND = 2e-8


def wait_price(winding):
    """Compare loadings of the same inventory on A, B and one store."""
    rows = [terminal(3, (i,), winding, stores=1) for i in range(3)]
    if len({item["baseline"] for item in rows}) != 1:
        raise ValueError("The controller changed the baseline")
    a, b, store = (item["switches"][0] for item in rows)
    return [(x-store)/supply.dynamics.PHASE_DENOMINATOR for x in (a, b)]


def launch(ports, report, tag):
    """Map one B constant mode to a sharp booking by a real spatial reflection."""
    v = ports.packet(report, tag)
    n = len(ports.targets)
    source = np.zeros_like(v)
    source[tag*n:(tag+1)*n] = 1/np.sqrt(n)
    difference = source-v
    difference /= np.linalg.norm(difference)
    return np.r_[0*source, source], np.r_[0*v, v], np.r_[0*difference, difference]


def reflect(u, v):
    return v-2*np.vdot(u, v)*u


def negative(h, v, limit, gap, nodes=NODES):
    """Occupied weight on the negative band via the sign of the original free generator."""
    if gap < .025 or limit > 1.18 or nodes < NODES:
        raise ValueError("Check sign interpolation domain")
    x = limit**2*np.cos(np.pi*(np.arange(nodes)+.5)/(2*nodes))**2
    coeff = dct(1/np.sqrt(gap**2+x), type=2)/nodes
    left = h @ v

    def scaled(a):
        return (2/limit**2)*(h @ (h @ a)-gap**2*a)-a

    previous, current = v, scaled(v)
    total = coeff[0]*np.vdot(left, previous)/2+coeff[1]*np.vdot(left, current)
    for c in coeff[2:]:
        previous, current = current, 2*scaled(current)-previous
        total += c*np.vdot(left, current)
    if abs(total.imag) > ROUND:
        raise ValueError("Unresolved occupation")
    return (np.vdot(v, v).real-total.real)/2


def detectors(ports, q, report, tag, costs):
    """Propagate the detected column backwards. Include blocking by the whole sea."""
    n = q.shape[0]
    gap = (costs[1]-costs[0])/2
    h = transport.hamiltonian(q, (-gap, gap))
    blank = transport.hamiltonian(q, (0., 0.))
    source, packet, u = launch(ports, report, tag)
    v = reflect(u, pulse.apply(-blank, pulse.apply(-blank, packet)))
    if np.linalg.norm(h @ source-gap*source) > 1e-12:
        raise ValueError("The launch is not a stationary addition")
    return_part = np.vdot(source, v)
    v0 = v-return_part*source
    if abs(return_part.imag) > ROUND or abs(np.linalg.norm(v)-1) > ROUND:
        raise ValueError("Check free propagation")
    occupied = negative(h, v0, ports.limit, gap)
    empty = np.vdot(v0, v0).real-occupied
    if not 0 < empty <= 1 or not 0 <= occupied <= 1:
        raise ValueError("No visible release")
    return dict(report=report, tag=tag, blocked=occupied, stay=abs(return_part)**2,
                empty=empty, a_weight=float(np.linalg.norm(v[:n])**2))


def observe(receiver, waits, costs, rng, *, slip=0.):
    """Read misses on independent forward and reversed second releases."""
    angle = waits*(costs[1]-costs[0])/2+slip
    p = receiver["empty"]*np.array([np.cos(angle)**2, np.sin(angle)**2])
    return dict(count=waits, misses=motion.draw(rng, p), rates=p)


def bounds(reading):
    value = np.asarray(reading["misses"])/motion.COPIES
    return np.clip(value[None, :]+np.array([[-1], [1]])*(motion.pad()+ROUND), 0., 1.)


def infer(readings):
    """Infer from integer counts on the short branch of the one-count comparison."""
    return from_bands({stop: bounds(readings[stop]) for stop in (1, 8)
                       if readings[stop]["count"] == stop})


def from_bands(bands):
    """The first wait sets the branch for the second."""
    intervals = []
    for stop in (1, 8):
        if stop not in bands or (stop > 1 and stop*intervals[0][1] >= np.pi/2):
            raise ValueError("Ambiguous clock branch")
        low, high = bands[stop]
        if low[0] <= 0 or low[1] <= 0:
            raise ValueError("Unresolved return")
        intervals.append(np.arctan(np.sqrt([low[1]/high[0], high[1]/low[0]]))/stop)
    lo, hi = max(x[0] for x in intervals), min(x[1] for x in intervals)
    if lo > hi:
        raise ValueError("The two waits exclude a common reading")
    return dict(bands=intervals, interval=[lo, hi])


def predict(zero, interval):
    if zero["count"] != 0:
        raise ValueError("Use a zero-wait control")
    return extrapolate(bounds(zero)[:, 0], interval)


def extrapolate(blank, interval):
    x, y = 11*np.asarray(interval)
    if not 0 < x <= y < np.pi/2:
        raise ValueError("The reserved clock is beyond the short branch")
    low, high = blank
    return np.array([[low*np.cos(y)**2, low*np.sin(x)**2],
                     [high*np.cos(x)**2, high*np.sin(y)**2]])


def trial(ports, q, costs, rng):
    first = detectors(ports, q, 0, 0, costs)
    training = {j: observe(first, j, costs, rng) for j in (0, 1, 8)}
    result = infer(training)
    other = detectors(ports, q, 1631, 1, costs)
    zero = observe(other, 0, costs, rng)
    forecast = predict(zero, result["interval"])
    held = observe(other, 11, costs, rng)
    mismatch = observe(other, 11, costs, rng, slip=.006)
    allowance = motion.pad()+ROUND
    if np.any(held["misses"]/motion.COPIES < forecast[0]-allowance) or np.any(
            held["misses"]/motion.COPIES > forecast[1]+allowance):
        raise ValueError("The other tag and report missed the prediction")
    if mismatch["misses"][1]/motion.COPIES <= forecast[1, 1]+allowance:
        raise ValueError("The changed phase was not resolved")
    for record in [*training.values(), zero, held, mismatch]:
        if max(abs(record["rates"]-record["misses"]/motion.COPIES)) > motion.pad():
            raise ValueError("Check the count intervals")
    return dict(first=first, training=training, reading=result, other=other,
                zero=zero, forecast=forecast, held=held, mismatch=mismatch)
