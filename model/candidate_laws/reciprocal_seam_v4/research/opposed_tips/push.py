"""Launch one extra spin from rest. Compare the filled and loaded records after a kick."""

from math import asin, atan2, cos, log, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import eigh

from ..charged_tip import meter, tip
from . import contacts

FIELDS = (0, -1)
ANGLE = pi/512
COUNTS = 128
DIAL = (1, 16, 256, 4096)
# The second pulse and its terminal work readers are separate from the current fit.
HOLD = 2*ANGLE
STEPS = 4096
DURATION = 32768
WAITS = (8, 64, 512, 4096, 32768)


def spin(f, hand, j=0, *, prepared=None):
    """Project onto a half-turn flag while retaining the two probabilities."""
    if hand not in (1, -1):
        raise ValueError("Invalid flag")
    x = tip.cool(f=f)[0] if prepared is None else prepared
    v = (x+hand*contacts.axis(j) @ x)/2
    weight = float(np.linalg.norm(v)**2)
    return v/sqrt(weight), weight


def pulse(f, angle=ANGLE, counts=COUNTS, *, prepared=None, **settings):
    """Evolve all occupied columns, with a second bank for one additional lower."""
    p = (angle, 0., 0.)
    h = contacts.release(p, f, **settings)
    e, u = eigh(h)
    step = (u*np.exp(-1j*counts*e)) @ u.conj().T
    # The reference fills every second-rail slot at rest.
    full = step[:, contacts.N:]
    rows = []
    for hand in (1, -1):
        x, prob = spin(f, hand, prepared=prepared)
        home = np.r_[x, 0*x]
        away = np.r_[0*x, x]
        # Positive flag of the signed link current divided by the contact gain.
        plus = (home-1j*hand*np.exp(1j*hand*angle)*away)/sqrt(2)
        readers = np.column_stack((away, plus))
        ref = np.linalg.norm(readers.conj().T @ full, axis=1)**2
        loaded = ref+abs(readers.conj().T @ step @ home)**2
        if min(*ref, *loaded) < -1e-10 or max(*ref, *loaded) > 1+1e-10:
            raise ValueError("Invalid occupation")
        rows.append(dict(hand=hand, probability=prob,
                         rates=np.clip([ref, loaded], 0., 1.).tolist()))
    return rows


def dial(hits, trials, error):
    """Phase plate readings at increasing windings. No signal energy enters."""
    lo, hi = 0., pi/2
    for t, (a, b) in zip(DIAL, hits, strict=True):
        x, y = 2*a/trials-1, 2*b/trials-1
        radius = 2*sqrt(2)*error
        norm = np.hypot(x, y)
        if radius >= norm:
            raise ValueError("No direction in the dial")
        v, w = atan2(y, x), asin(radius/norm)
        possible = []
        for j in range(t//4+2):
            a = max(lo, (v+2*pi*j-w)/t)
            b = min(hi, (v+2*pi*j+w)/t)
            if a <= b:
                possible.append((a, b))
        if len(possible) != 1:
            raise ValueError("Ambiguous dial")
        lo, hi = possible[0]
    return lo, hi


def invert(hits, trials, error, angle, gain):
    """Divide the spin-averaged current by the transfer on fresh copies."""
    data = np.asarray(hits)/trials
    if data.shape != (2, 2, 2) or np.any((data < 0) | (data > 1)):
        raise ValueError("Missing or invalid bank")
    z, plus = np.mean(data[:, 1]-data[:, 0], axis=0)
    j = 2*plus-1
    if not z > 2*error or not j > 4*error:
        raise ValueError("No resolved forward response")
    rest, inertia = [], []
    for i, d in enumerate((-error, error)):
        ratio = (j+4*d)/(z-2*d)*tan(angle[i]/2)
        rest.append(float(gain[i]*ratio))
        inertia.append(float(ratio/gain[1-i]))
    return dict(transfer=float(z), current=float(j), rest=rest, inertia=inertia)


def sample(trials=4_000_000, seed=809, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid count plan")
    rng = np.random.default_rng(seed)
    rates = 2*len(DIAL)+8*len(FIELDS)+3
    error = sqrt(log(2*rates/risk)/(2*trials))+1e-8
    # Use neutral releases alone for the gain. Ignore the charged rest meter entirely.
    neutral = tip.cable(4)
    arrivals = [float(abs(neutral.evolve(t)[1])**2) for t in (1, 63, 1023)]
    gain_hits = rng.binomial(trials, arrivals)
    tail = risk/(2*rates)
    data = [meter.interval(k, trials, tail) for k in gain_hits]
    gain = [asin(sqrt(x)) for x in data[0]]
    for t, pair in zip((63, 1023), data[1:], strict=True):
        gain = meter.refine(gain, 2*t, [1-2*v for v in pair])
    dial_rates = [[(1+cos(t*ANGLE))/2, (1+sin(t*ANGLE))/2] for t in DIAL]
    dial_hits = rng.binomial(trials, dial_rates)
    angle = dial(dial_hits, trials, error)
    rows = []
    for f in FIELDS:
        banks = pulse(f)
        k = rng.binomial(trials, [r["rates"] for r in banks])
        fit = invert(k, trials, error, angle, gain)
        rows.append(dict(field=f, banks=banks, hits=k.tolist(), **fit))
    return dict(trials=trials, seed=seed, risk=risk, rates=rates, error=error,
                gain_hits=gain_hits.tolist(), gain=gain, dial_hits=dial_hits.tolist(),
                angle=angle, counts=COUNTS, rows=rows)


def forecast(readings):
    """Use only the two measured ranges, the calibrated plate and the neutral gain."""
    a, b = readings["angle"]
    g, h = readings["gain"]
    out = []
    for row in readings["rows"]:
        m, n = row["rest"]
        # The held-out pulse traverses the same phase plate twice per step.
        low = 4*g*g*sin(a)**2
        high = 4*h*h*sin(b)**2
        interval = (low/(sqrt(n*n+low)+n), high/(sqrt(m*m+high)+m))
        out.append(dict(field=row["field"], recoil=interval))
    return out
