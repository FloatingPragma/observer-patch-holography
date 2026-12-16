"""Standing meter and moving fringes of the repeated charge, with all counts."""

from itertools import product
from math import asin, atan, floor, log, pi, sin, sqrt

import numpy as np

from ...interchange.reserve import switch
from . import repeat


COPIES = 2**30
RISK = .00025
RADIUS = sqrt(log(2/RISK)/(2*COPIES))


def angle(work, limit, field):
    """Positive angle of the real part of the one-count unitary."""
    return np.arctan2(np.sqrt(np.sin(field)**2+np.cos(field)**2*(work/limit)),
                      np.cos(field)*np.sqrt(1-work/limit))


def turn(work, limit, field):
    """Two-dimensional restriction to an input and its actual outgoing record."""
    s = sqrt(work/limit)
    c = sqrt(1-s*s)
    phases = np.exp(1j*np.array([-field, field]))
    return phases[:, None]*np.array([[c, -s], [s, c]])


def mode(pattern, k, field):
    work, speed = repeat.symbol(pattern, k)
    u = turn(work, pattern.limit, field)
    np.testing.assert_allclose(u.conj().T @ u, np.eye(2), rtol=0, atol=1e-14)
    value = float(np.arccos(np.clip(u.trace().real/2, -1., 1.)))
    np.testing.assert_allclose(value, angle(work, pattern.limit, field), rtol=0, atol=1e-12)
    if value == 0:
        raise ValueError("Neutral group velocity needs a nonzero pitch")
    return value, speed/(2*(pattern.limit-work)*np.tan(value))


def infer(omega, delta):
    """Difference-only inversion in the first quadrant, with no standing meter input."""
    if not 0 < delta < omega < pi/2:
        raise ValueError("Unresolved or aliased clock")
    return atan(2*sin((omega+delta)/2)*sin((omega-delta)/2)/sin(delta))


def interval(omega, delta):
    return [infer(omega[0], delta[1]), infer(omega[1], delta[0])]


def bounds(p):
    return [max(0., p-RADIUS), min(1., p+RADIUS)]


def fringe(rng, length, harmonic, phase, stop):
    """Sum the moving probability over all phase bins before sampling one bit."""
    if abs(stop*phase) >= pi/2:
        raise ValueError("Check first-lobe prediction")
    x = 2*pi*harmonic*np.arange(length)/length
    probability = abs(1+1j*np.exp(1j*(x-phase*stop)))**2/(2*length)
    p = float(probability @ ((1+np.cos(x))/2))
    np.testing.assert_allclose([probability.sum(), p], [1., .5+sin(phase*stop)/4], atol=1e-13)
    draws = int(rng.binomial(COPIES, p))
    rates = bounds(draws/COPIES)
    if rates[0] <= .5 or rates[1] >= .75:
        raise ValueError("Unresolved fringe")
    return dict(stop=stop, hits=draws, interval=[asin(4*u-2)/stop for u in rates])


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def route_count(cost, length, pairs):
    """Use only the three held dipoles. Every double change has one path."""
    single, both, axial = pairs
    if single <= 0:
        raise ValueError("Unresolved single change")
    ratio = (2*cost*(1-length**-3)-4*both-8*axial)/(4*single)
    if ratio <= 0:
        raise ValueError("No positive path solution")
    return ratio


def candidates(cost, length, intervals):
    """Test every positive integer triple admitted by the source equation."""
    target = 2*cost*(1-length**-3)
    low, high = (np.array(intervals)*np.array([4, 4, 8])[:, None]).T
    if min(low) <= 0 or np.any(high < low):
        raise ValueError("A positive dipole lower bound is required")
    # Include one extra integer to tolerate rounding of an exact quotient.
    ranges = [range(1, floor(target/x)+2) for x in low]
    return [row for row in product(*ranges)
            if low @ row <= target+1e-12 and high @ row >= target-1e-12]


def local_meter(cost, length, home, prices, stream):
    """The reader gets neither the standing price nor the route multiplicity."""
    rng = np.random.default_rng([2026120202, home, length, stream, 1])
    hits = [int(rng.binomial(COPIES, sin(2*sqrt(x))**2)) for x in prices]
    estimates = [[(asin(sqrt(u))/2)**2 for u in bounds(n/COPIES)] for n in hits]
    interval = [route_count(cost, length, row) for row in reversed(list(zip(*estimates)))]
    return dict(hits=hits, estimates=estimates, capacity=interval,
                triples=candidates(cost, length, estimates))


def reservation(field, bracket, bridge):
    """Purchase the zero modes on opposite copies. Debit the uniform return separately."""
    outcomes = {}
    gap = bracket[1]-bracket[0]
    if not 0 < gap < field/2:
        raise ValueError("Unresolved credit")
    for name, threshold in zip(("low", "high"), bracket):
        credit = 2*threshold+bridge
        for kind, a, b in (("ordinary", 0., 0.), ("common", 2*gap, 2*gap),
                           ("opposite", 2*gap, -2*gap)):
            debit = (field+a)+(field+b)+bridge
            u = switch([[1.]], [0.], [debit], credit)
            np.testing.assert_allclose(u.conj().T @ u, np.eye(len(u)), rtol=0, atol=1e-14)
            if len(u) == 2:
                # Success flag in the first row. Run the reverse from a paid pair.
                forward = u @ [1., 0.]
                backward = u.conj().T @ [1., 0.]
                outcomes[name+"_"+kind] = [float(abs(x[0])**2) for x in (forward, backward)]
            else:
                outcomes[name+"_"+kind] = [0., None]
    return outcomes


def compare(pattern, length, home, field, stream=0):
    """Hold out both the absolute probes and the mixed spatial setting."""
    rng = np.random.default_rng([2026120202, home, length, stream])
    q = 4*pi/length
    neutral, _ = mode(pattern, q*repeat.Y, 0.)
    paid, _ = mode(pattern, q*repeat.Y, field)
    free = fringe(rng, length, 1, neutral, length//2)
    moving = fringe(rng, length, 1, paid-field, length**2//256)
    bracket = interval(free["interval"], moving["interval"])
    # Independent angular calibration of the held pitch from the neutral stencil.
    mixed = q*repeat.MIXED
    work, _ = repeat.symbol(pattern, mixed)
    predicted = [float(angle(work, pattern.limit, f)-f) for f in reversed(bracket)]
    absolute = [.5+sin(64*f)/2 for f in bracket]
    if bracket[1]*64 >= pi/2:
        raise ValueError("Need a shorter absolute comparison")
    u = turn(0., pattern.limit, field)
    received = float(abs(1+1j*np.linalg.matrix_power(u, 64)[0, 0])**2/4)
    check = int(rng.binomial(COPIES, received))
    held, _ = mode(pattern, mixed, field)
    # The integer primitive phases of the mixed pitch are (3, -1, 3).
    extra = fringe(rng, length, 1, held-field, length**2//2048)
    bridge = pattern.cost/(2*length**3)
    purchases = reservation(field, bracket, bridge)
    counts = [int(rng.binomial(COPIES, sin(t*sqrt(field))**2)) for t in (2, 4)]
    first = bounds(counts[0]/COPIES)
    energy = [(asin(sqrt(p))/2)**2 for p in first]
    next_rate = [4*p*(1-p) for p in first]
    if first[1] > .5:
        raise ValueError("Check monotonicity of four-count forecast")
    return dict(home=home, neutral=free, moving=moving, inferred=bracket,
                held=extra, forecast=predicted, absolute=absolute, return_hits=check,
                taps=counts, meter=energy, four=next_rate, bridge=bridge, purchase=purchases,
                checks=[overlap(bracket, energy), overlap(predicted, extra["interval"]),
                        overlap(absolute, bounds(check/COPIES)),
                        overlap(next_rate, bounds(counts[1]/COPIES))])


def controls(pattern, field):
    speed2 = pattern.moment/(2*pattern.limit)
    # Curvature times price, divided by independently released neutral speed squared.
    ordinary = field/np.tan(field)

    def curvature(size, gain=1., additive=False):
        work, _ = repeat.symbol(pattern, size*repeat.Y)
        price = field+work if additive else angle(gain**2*work, pattern.limit, field)
        return float(2*(price-field)/size**2)

    def ratio(**settings):
        first = curvature(2**-10, **settings)
        second = curvature(2**-11, **settings)
        return float(field*(4*second-first)/(3*speed2))

    return dict(speed2=float(speed2), inertia=float(np.tan(field)),
                reciprocal=float(ordinary), additive=float(field*pattern.moment/speed2),
                half_gain=float(ordinary/4), common_after=float((field+.01)/np.tan(field)),
                sampled=[ratio(), ratio(additive=True), ratio(gain=.5)])
