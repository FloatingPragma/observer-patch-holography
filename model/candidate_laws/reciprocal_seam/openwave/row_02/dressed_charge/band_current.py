"""Signed drift and packet current on all 66 enrolled sites, with both ends free."""

from functools import cache
import json
from math import cos, factorial, hypot, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

from . import alternating_source as source

SIZE = 66
INDEX = np.arange(SIZE)
PARITY = (-1)**INDEX
# These phases diagonalize translation by two in the comparison calculation only.
Q = 2*pi*np.arange(SIZE//2)/SIZE - pi/2
LIMIT = 1/8
COPIES = 2**26
# (gain, relative phase sign, participating observer records)
SCHEDULE = ((1, 1, 6), (1, -1, 6), (1, 1, 3), (1, 1, 12), (.5, 1, 6), (.5, 1, 12))


@cache
def spectrum(gain):
    path, branches = source.source(SIZE)
    squares = source.verify(path, branches)[2]
    # Remove the common scalar. Keep the two end diagonal corrections.
    diagonal = np.array(squares)/36 - float(source.offset(SIZE))
    diagonal[[0, -1]] -= gain/2
    return eigh_tridiagonal(diagonal, np.full(SIZE-1, -gain/2))


def release(launch, gain, records):
    """Complete address law. No observations between launch and readout."""
    values, modes = spectrum(gain)
    final = modes @ (np.exp(-1j*values*records/3) * (modes.T @ launch))
    return abs(final)**2


def drift(launch, gain, records):
    return float((release(launch, gain, records)-abs(launch)**2) @ INDEX * 3/records)


def boundary(launch, gain, time, limit=LIMIT):
    """Duhamel bound on mean velocity bias from replacing the open ends by a ring."""
    support = np.flatnonzero(launch)
    d = int(min(support[0], SIZE-1-support[-1]))
    tail = (time*hypot(gain, limit))**d/factorial(d)
    return 2*gain**2*time*tail/((d+1)*(d+2)) + gain*tail**2/(2*(2*d+1))


def doublet(sign=1):
    """Canonical output of booked_doublet, removing a common unobserved phase."""
    launch = np.zeros(SIZE, complex)
    launch[[32, 34]] = np.array([1, -1j*sign])/sqrt(2)
    return launch


def booked_doublet(sign=1, herald=1):
    """Route either sharp outcome, then echo the splitter's electric phase."""
    incoming = source.load(SIZE)[herald]
    if not np.isclose(abs(incoming)**2, .5):
        raise ValueError("The launch herald changed")
    field = np.exp(-1j*np.array(source.verify(*source.source(SIZE))[2])/108)
    wave = np.zeros(SIZE, complex)
    wave[herald] = incoming/abs(incoming)
    # Each pulse lists its starting site and the phase of its dressed odd part.
    pulses = [(0, -1 if herald else 1)] + [(j, -1) for j in range(32)]
    pulses += [(32, -1j*sign), (32, -1), (33, -1)]
    for j, phase in pulses:
        a, b = wave[j:j+2]
        even, odd = (a+b)/2, phase*(a-b)/2
        wave[j:j+2] = even+odd, even-odd
        wave *= field
    return wave


def response(delta, gain, time):
    """Signed drift predicted for the even doublet on the comparison ring."""
    energy = np.hypot(delta, gain*np.sin(Q))
    # Here Q misses zero. The integral used in CURRENT.md also covers E=0.
    weights = np.sin(2*Q)**2 * (1-np.sinc(2*time*energy/pi))/energy**2
    return float(gain**2 * delta * weights.sum()/SIZE)


def slope(gain, time):
    """Global Lipschitz bound on response over the declared search interval."""
    return gain**2/4 * (2*time**2/3 + 4*time**4*LIMIT**2/15)


def fit(reading):
    return brentq(lambda d: response(d, 1, 2)-reading, -LIMIT, LIMIT, xtol=1e-15)


def signed_trial(seed=26612663):
    """One simulated training mean and five held means, with joint 99% errors."""
    rng = np.random.default_rng(seed)
    rows = []
    ell = log(2*len(SCHEDULE)/.01)
    for gain, sign, records in SCHEDULE:
        time = records/3
        launch = booked_doublet(sign)
        p = release(launch, gain, records)
        average = (INDEX-33)/time
        counts = rng.multinomial(COPIES, p)
        observed = float(counts @ average/COPIES)
        error = ((gain+1/time)*sqrt(2*ell/COPIES)
                 + 2*(SIZE-1)*ell/(3*time*COPIES) + boundary(launch, gain, time))
        rows.append(dict(gain=gain, sign=sign, records=records, mean=float(p @ average),
                         observed=observed, radius=error))
    training, *held = rows
    lo, hi = (fit(training["observed"]+s*training["radius"]) for s in (-1, 1))
    for row in held:
        gain, time = row["gain"], row["records"]/3
        row["prediction"] = row["sign"]*response((lo+hi)/2, gain, time)
        row["prediction_radius"] = (hi-lo)/2*slope(gain, time)
    return dict(copies=COPIES, seed=seed, training=training, inferred=[lo, hi], held=held)


def packet(q, band, gain, delta):
    """Sixteen cells of a real sine window. The spinor is a preparation setting."""
    launch = np.zeros(SIZE, complex)
    cells = np.arange(16)
    envelope = sqrt(2/17)*np.sin(pi*(cells+1)/17)
    angle = np.arctan2(gain*sin(q), delta)/2
    spinor = (cos(angle), sin(angle)) if band == 1 else (-sin(angle), cos(angle))
    for r in (0, 1):
        indices = 16+2*cells+r
        launch[indices] = envelope*spinor[r]*np.exp(1j*(pi/2+q)*indices)
    return launch


def coherence(launch, span):
    """Separate matchings of pairs or triples. Untouched addresses score zero."""
    answer = 0j
    for start in range(span+1):
        i = np.arange(start, SIZE-span, span+1)
        a, b = launch[i], launch[i+span]
        for phase in (1, -1j):
            plus = abs(a+phase*b)**2/2
            minus = abs(a-phase*b)**2/2
            answer += phase.conjugate() * (plus-minus).sum()/2
    return complex(answer)


def current(launch, gain, delta):
    """Decode a real-spinor carrier from the same finite windows on both banks."""
    z1, z2 = coherence(launch, 1), coherence(launch, 2)
    window = (1+abs(z2))/2
    z = float(PARITY @ abs(launch)**2)
    return dict(q=float(np.angle(-z2)/2), overlap=abs(z2), raw_velocity=gain*z1.imag,
                velocity=gain*z1.imag/window, centered=delta*z-gain*z1.real/window)


def forecast(launch, gain, time, delta):
    """Compare the band current alone with its coherent finite-time mean."""
    transform = sqrt(2/SIZE)*np.exp(-1j*np.outer(Q+pi/2, INDEX))
    a, b = (transform[:, r::2] @ launch[r::2] for r in (0, 1))
    x, y = 2*(a.conj()*b).real, 2*(a.conj()*b).imag
    z = abs(a)**2-abs(b)**2
    energy = np.hypot(delta, gain*np.sin(Q))
    nx, nz = gain*np.sin(Q)/energy, delta/energy
    weight = nx*x+nz*z
    parallel = nx*weight
    angle = 2*time*energy
    beat = (x-parallel)*np.sinc(angle/pi) - nz*y*(1-np.cos(angle))/angle
    velocity = gain*np.cos(Q)
    return dict(group=float(velocity @ parallel), beat=float(velocity @ beat),
                predicted=float(velocity @ (parallel+beat)),
                upper_weight=float((1+weight.sum())/2),
                end_error=boundary(launch, gain, time))


def packet_trial(gain=1):
    """Use the unrounded training law for this comparison of expected readings."""
    delta = fit(drift(doublet(), 1, 6))
    result = []
    for q, band in ((1/384, 1), (pi/6, 1), (pi/3, 1), (-pi/6, 1), (pi/6, -1)):
        launch = packet(q, band, gain, delta)
        result.append(dict(band=band, **current(launch, gain, delta),
                           **forecast(launch, gain, 4, delta),
                           measured=drift(launch, gain, 12)))
    return result


if __name__ == "__main__":
    print(json.dumps(dict(signed=signed_trial(), full=packet_trial(), half=packet_trial(.5)),
                     indent=2, allow_nan=False))
