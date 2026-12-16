"""Gap from first and third odd moments on a moving, spin-unresolved charge."""

import json
from math import comb, exp, factorial

import numpy as np
from scipy.special import jv

from ... import survey
from .. import loop, motion, supply, transport
from . import calibration, pulse

STOP = 30
DEGREE = 120
LIMIT = 1.2
NEW = np.array([-2., 1., 2.])/3
MAX_COUNT = 131071


def harmonics():
    """Sine coefficients for theta and theta cubed. Truncate in x=sin²(theta/2)."""
    square = np.zeros(STOP)
    slope = np.zeros(STOP)
    for n in range(1, STOP+1):
        a = 2*4**n/(n*n*comb(2*n, n))
        if n < STOP:
            square[n] = a
        slope[n-1] = n*a/4
    cubic = np.convolve(slope, square)[:STOP]
    powers = np.ones(1)
    terms = np.zeros((2, 2*STOP+1))
    for j in range(STOP):
        start = STOP-j-1
        waves = np.convolve(powers, [-.5, 0., .5])
        terms[:, start:start+len(waves)] += np.outer([slope[j], cubic[j]], waves)
        powers = np.convolve(powers, [-.25, .5, -.25])
    return 2*terms[:, STOP+1:]


def tail():
    x = np.sin(LIMIT/2)**2
    first = x**STOP/(1-x)
    third = 4*first*(STOP+x/(1-x))
    return first, third


def propagation_bound():
    size = LIMIT*STOP/2
    first = DEGREE+1
    return 2*size**first/factorial(first)*exp(size**2/(first+1))/(1-size/(first+1))


def histories(ports, h, direction):
    """Project every integer count before mixing. Do not retain 30 full wave arrays."""
    s, t = pulse.ends(ports)
    f = np.tile(np.exp(1j*pulse.PITCH*(ports.positions @ direction)), 8)[:, None]
    source = np.hstack((f*s, f.conj()*s))
    out = np.hstack((f*t, -f.conj()*t))/2

    def trace(v):
        return out[:, :2].conj().T @ v[:, :2]+out[:, 2:].conj().T @ v[:, 2:]

    previous = source
    current = (h @ previous)/LIMIT
    moments = [trace(current)]
    for j in range(2, DEGREE+1):
        previous, current = current, (2/LIMIT)*(h @ current)-previous
        if j % 2:
            moments.append(trace(current))
    odd = np.arange(1, DEGREE+1, 2)
    times = np.arange(1, STOP+1)
    kernel = 2*(-1.)**(odd//2)*jv(odd[None, :], LIMIT*times[:, None])
    # h has diagonal biases of opposite sign. Its even powers cannot transfer B to A.
    wave = np.einsum("ij,jkl->ikl", kernel, moments)
    np.testing.assert_allclose(wave[0], 1j*pulse.matrix(ports, h, pulse.PITCH*direction),
                               atol=2e-13, rtol=0)
    return wave


def extend(angles, s, n, rng):
    """Choose one longer stop whose whole coarse interval lies between consecutive zeros and peaks."""
    centre = angles.mean()
    period = int(np.floor(2000*n*centre/np.pi))
    count = int((period+.25)*np.pi/centre) | 1
    phase = count*angles-np.pi*period
    if not .25 < phase[0] <= phase[1] < 1.25:
        raise ValueError("The coarse reading leaves a possible harmonic alias")
    hits = int(motion.draw(rng, calibration.amplify(s, count)**2))
    means = hits/motion.COPIES+np.array([-1., 1.])*motion.pad()
    refined = (np.arcsin(np.sqrt(np.clip(means, 0., 1.)))+period*np.pi)/count
    if refined[0] > angles[1] or refined[1] < angles[0]:
        raise ValueError("Disjoint long and short clock readings")
    return refined, dict(count=count, period=period, hits=hits)


def meter(matrix, weights, remainder, rng, long_rng):
    """Read an unscaled strength. No prior energy enters the amplifier schedule."""
    budget = np.linalg.norm(weights, 1)
    transfer = np.einsum("i,ijk->jk", weights/budget, matrix)
    s = calibration.strength(transfer)
    np.testing.assert_allclose(transfer.conj().T @ transfer, s*s*np.eye(2), rtol=0, atol=1e-14)
    n = 1
    stops = []
    for _ in range(6):
        hits = int(motion.draw(rng, calibration.amplify(s, n)**2))
        stops.append((n, hits))
        means = hits/motion.COPIES+np.array([-1., 1.])*motion.pad()
        angles = np.arcsin(np.sqrt(np.clip(means, 0., 1.)))/n
        # The next count is determined solely by this interval.
        if n*angles[0] > .55:
            width = remainder+budget*(calibration.NUMERIC+propagation_bound())
            low, high = budget*np.sin(angles)+np.array([-width, width])
            refined, extra = extend(angles, s, n, long_rng)
            left, right = budget*np.sin(refined)+np.array([-width, width])
            return dict(range=[max(0., left), right], short=[max(0., low), high],
                        stops=stops, budget=budget, extra=extra)
        upper = angles[1]+2*calibration.NUMERIC
        next_n = min(MAX_COUNT, int(1.15/upper))
        next_n -= 1-next_n % 2
        if next_n <= n:
            break
        n = next_n
    raise ValueError("No resolved unaliased charge strength")


def collect(ports, q, prices, direction, rng, long_rng):
    if np.hypot(max(abs(x) for x in prices), ports.limit) > LIMIT or sum(prices) != 0:
        raise ValueError("Check spectral range and common reference")
    h = transport.hamiltonian(q, prices)
    wave = histories(ports, h, direction)
    a, b = harmonics()
    first, third = tail()
    records = {name: meter(wave, weights, remainder, rng, long_rng) for name, weights, remainder in (
        ("one", a, first), ("plus", a+b, first+third), ("minus", a-b, first+third))}
    # Independent generator check. It never sets a reading or an amplifier count.
    exact = pulse.matrix(ports, h, pulse.PITCH*direction, lambda op, v: op @ v)
    cube = pulse.matrix(ports, h, pulse.PITCH*direction, lambda op, v: op @ (op @ (op @ v)))
    for key, block in (("one", exact), ("plus", exact+cube), ("minus", exact-cube)):
        for field in ("short", "range"):
            lo, hi = records[key][field]
            if not lo <= calibration.strength(block) <= hi:
                raise ValueError("Direct generator outside the inferred count interval")
    return records


def response(records, field):
    a, b, c = [np.array(records[k][field]) for k in ("one", "plus", "minus")]
    if a[0] <= 0:
        raise ValueError("No measured current")
    numerator = b**2-c[::-1]**2
    limits = numerator[:, None]/(4*a[None, :]**2)
    return np.array([limits.min(), limits.max()])


def infer(charged, neutral, field="range"):
    squared = response(charged, field)-response(neutral, field)[::-1]
    return dict(squared=squared, gap=np.sqrt(squared) if squared[0] > 0 else None)


def run():
    data = survey.recover()
    records = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes={})
    costs = supply.price(loop.selection()["bias"])
    for i, home in enumerate(data.homes):
        rng = np.random.default_rng([2026120202, home, 5])
        long_rng = np.random.default_rng([2026120202, home, 6])
        ports = transport.build(data, optical=i == 0)
        q = ports.operator()
        readings = {}
        for name, axis in (("reserved", NEW), ("axis", np.eye(3)[0])):
            neutral = collect(ports, q, (0., 0.), axis, rng, long_rng)
            loaded = collect(ports, q, costs, axis, rng, long_rng)
            # Change every charged transfer uniformly, preserving ports, tags and rotations.
            changed = collect(ports, .75*q, costs, axis, rng, long_rng)
            readings[name] = dict(neutral=neutral, loaded=loaded, changed=changed,
                                  short=infer(loaded, neutral, "short"),
                                  common=infer(loaded, neutral), slower=infer(changed, neutral))
        for row in readings.values():
            for key in ("short", "common"):
                interval = row[key]["gap"]
                if interval is None or not interval[0] < costs[1] < interval[1]:
                    raise ValueError("Pulse prediction missed the independent electrical price")
            if row["slower"]["squared"][1] >= 0:
                raise ValueError("The slower control still allows a nonnegative squared gap")
        records["homes"][home] = readings
    return records


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
