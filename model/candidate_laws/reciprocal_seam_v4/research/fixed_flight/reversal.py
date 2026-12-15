"""Read the two phases with an unknown affine detector by exchanging its inputs."""

from itertools import product
from math import asin, atan, atan2, hypot, log, pi, sqrt, tan

import numpy as np

from ..active_recoil import meters
from . import plan, reader

TRIALS = 2**36
ERROR = sqrt(log(2*1024/.01)/(2*TRIALS))+1e-8
SEED = 1613


def sensor(a, b, rng, *, slip, drift):
    """Four settings on the same output. Match the gain on the blank and loaded copies."""
    records = []
    for j, (left, right) in enumerate(((a, b), (b, a))):
        lag = slip+j*drift
        baseline, gain = ((.12, .72), (.23, .53))[j]
        probabilities = []
        for phase in (1, -1, 1j, -1j):
            plus = (left+phase*np.exp(1j*lag)*right)/sqrt(2)
            p = [np.linalg.norm(plus[:, :n])**2/24 for n in (24, 48)]
            probabilities.append(baseline+gain*np.array(p))
        records.append(rng.binomial(TRIALS, probabilities).tolist())
    return records


def collect(guide, y, clicks, rng, *, drift=0.):
    q = reader.pitch(clicks)
    index = round(q*plan.SIZE/(2*pi)) % plan.SIZE
    u = guide.waves[1, index]
    blank, extra = u[:, 24:], u[:, :24] @ y
    live = np.column_stack((blank, extra))
    moving = sensor(live[:24], meters.Z @ live[24:], rng, slip=pi/12, drift=drift)
    split = np.column_stack((blank[24:], extra[24:]/sqrt(2)))
    parked = np.column_stack((np.zeros((24, 24)), y/sqrt(2)))
    clock = sensor(meters.Z @ split, parked, rng, slip=-pi/5, drift=drift)
    return dict(moving=moving, clock=clock)


def pilot(y, rng, drift):
    """Split the same donor equally on a bypass. No moving time or input price."""
    split = np.column_stack((np.zeros((24, 24)), y/sqrt(2)))
    return dict(moving=sensor(split, split, rng, slip=pi/12, drift=drift),
                clock=sensor(split, split, rng, slip=-pi/5, drift=drift))


def contrast(records):
    """One complex contrast per order. The constant phase cancels in their ratio."""
    counts = np.asarray(records)
    if (counts.shape != (2, 4, 2) or counts.dtype.kind not in "iu"
            or np.min(counts) < 0 or np.max(counts) > TRIALS):
        raise ValueError("Invalid reversal record")
    z = ((counts[:, :, 1].astype(float)-counts[:, :, 0])/TRIALS) @ [1, -1, 1j, -1j]
    error = 4*sqrt(2)*ERROR
    if np.min(abs(z)) <= error:
        raise ValueError("No reversal contrast")
    return z[1]*z[0].conjugate(), sum(asin(error/abs(w)) for w in z)/2


def recover(records, factor, reference):
    z, radius = contrast(records)
    if reference is not None:
        ref, err = contrast(reference)
        z *= ref.conjugate()
        radius += err
    z *= factor
    x = atan2(z.imag, z.real)/2
    radius += 1e-6
    if abs(x)+radius >= pi/2:
        raise ValueError("Unresolved half phase")
    return [x-radius, x+radius]


def invert(angle, k, limit):
    def response(m):
        e = hypot(k, m)
        return atan(m*tan(e)/e)

    if k <= 0 or hypot(k, limit) >= pi/2 or abs(angle) >= response(limit):
        raise ValueError("Outside the monotone phase interval")
    lo, hi = -limit, limit
    for _ in range(52):
        x = (lo+hi)/2
        if response(x) < angle:
            lo = x
        else:
            hi = x
    return (lo+hi)/2


def infer(tag, launch, data, reference=None):
    d = 1-np.exp(1j*reader.pitch(launch))
    if not abs(d):
        raise ValueError("No reference transfer")
    speed = reader.speed(tag)
    ref = {} if reference is None else reference
    angle = recover(data["moving"], -d.conjugate()**2, ref.get("moving"))
    mean = recover(data["clock"], -d**2, ref.get("clock"))
    bounds = [invert(x, abs(d)*g, speed[1]) for x, g in product(angle, speed)]
    motion = [min(bounds)-1e-12, max(bounds)+1e-12]
    return dict(motion=motion, mean=mean, price=np.add(mean, motion).tolist())
