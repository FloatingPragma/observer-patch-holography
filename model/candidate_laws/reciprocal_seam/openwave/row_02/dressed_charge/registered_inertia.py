"""Two exchanges separated by free field records on the registered Level 202 links."""

import json
from math import cos, log, pi, sin, sqrt

import numpy as np

from . import label_clock as clock

KICK = pi/3
SHOTS = 2**37
SEED = clock.reg.SEED + 3
# (exchange exposure, intervening free field records). None means one exchange.
PULSES = ((pi/2, None), (pi/6, None), (1/3, None), (1/3, 1), (pi/2, 1), (pi/2, 0))
EPS = sqrt(log(2*2*4*len(PULSES)/.01)/(2*SHOTS)) + 1e-10


def aperture():
    """Check that the charged and neutral travellers use the same three bonds."""
    data, _, lower, boundary, ops, *_ = clock.source()
    if data["words"]["deliver"] != [[0, 1], [2, 3], [4, 5]]:
        raise ValueError("Expected the three disjoint deliveries")
    neutral = data["checks"]["neutral"]
    words = [entry["base"] for entry in neutral]
    received = [neutral[(i-1) % 3]["after_cycle_and_delivery"] for i in range(3)]
    for j, (left, right) in enumerate(zip(words, received, strict=True)):
        for side, word in enumerate((left, right)):
            mobile = [0]*6
            mobile[2*j + side] = 4
            if word["stocks"] != mobile + [1, 2, 3, 5] or word["field"] != words[0]["field"]:
                raise ValueError("Neutral delivery must swap an upper and a vacancy")
    upper = np.array([w["field"] for w in words+received])
    return clock.spectrum(boundary, lower), clock.spectrum(boundary, upper), ops


def overlap(x, y):
    """Coherent field inner product, bra x, ket y."""
    return np.exp(np.vdot(x, y) - (np.vdot(x, x).real + np.vdot(y, y).real)/2)


def flight(spectrum, tau, wait, kick, translated=False):
    """Keep both paths into each arm, trace every field outcome at the end."""
    ground, a, angle = spectrum
    X = np.array([[cos(tau/2), 1j*sin(tau/2)], [1j*sin(tau/2), cos(tau/2)]])
    opening = np.array([1., np.exp(1j*kick)])/sqrt(2)
    result = np.zeros((2, 3))
    for j in range(3):
        branches = []
        for source in range(2):
            # Amplitude relative to the signed word translation.
            z = np.zeros(2) if translated else -a[j+3*source]
            for arm in range(2):
                out = opening[source]*X[arm, source]
                if wait is None:
                    branches.append((out*np.eye(2)[arm], z))
                    continue
                i = j+3*arm
                # D(-a_i) R D(a_i) in the frame that follows the exchange.
                u = (z+a[i])*np.exp(-1j*wait*angle)
                phase = np.exp(1j*(a[i] @ u.imag - wait*clock.H*ground[i]))
                branches.append((out*phase*X[:, arm], u-a[i]))
        for amp, x in branches:
            for other, y in branches:
                result[:, j] += (amp.conj()*other*overlap(x, y)).real
    if np.min(result) < -1e-12 or np.max(abs(result.sum(axis=0)-1)) > 1e-12:
        raise ArithmeticError("Lost an arm or a field outcome")
    return result.clip(0, 1)


def registered(ops, arrivals):
    """Each entry is a joint probability for first cable and final delivery bank."""
    # The three disjoint endpoints leave the pair index orthogonal.
    weights = np.array([np.sum(abs(op)**2, axis=1)/3 for op in ops[0]])
    return weights @ arrivals.T


def difference(counts):
    """B probability at positive imprint minus B probability at negative imprint."""
    x = np.asarray(counts)
    if (x.shape not in ((2, 1, 2), (2, 3, 2)) or x.dtype.kind not in "iu" or
            x.min() < 0 or x.max() > SHOTS or np.any(x.sum(axis=(1, 2)) != SHOTS)):
        raise ValueError("Incomplete endpoint banks")
    contrast = np.diff(x[:, :, 1].sum(axis=1).astype(float))[0]/SHOTS
    return contrast + np.array([-2*EPS, 2*EPS])


def weigh(long, short):
    """Fit gain and visibility on the first rising branch from endpoint counts."""
    a, b = difference(long), difference(short)
    if min(a[0], b[0]) <= 0:
        raise ValueError("No resolved positive response")
    square = (3 - a[::-1]/b)/4
    if square[0] <= 0 or square[1] >= .75:
        raise ValueError("No resolved gain on the selected branch")
    u = np.sqrt(square)
    gain = 6*np.arcsin(u)/pi
    visibility = b/(sin(KICK)*u[::-1])
    if visibility[0] > 1:
        raise ValueError("Visibility exceeds one")
    # arcsin(u)/u increases. Keep the shared u in the mass inverse.
    mass = (2*sin(KICK)*u/(gain*b))[::-1]
    return dict(gain=gain.tolist(), visibility=visibility.tolist(), mass=mass.tolist())


def frozen(fit, duration):
    """Forecast a held exposure with the field parked between exchanges."""
    lo, hi = np.array(fit["gain"])*duration
    if hi-lo >= pi:
        raise ValueError("Unresolved rotation")
    bounds = [sin(lo), sin(hi)]
    peak = pi/2 + pi*np.ceil((lo-pi/2)/pi)
    if peak <= hi:
        bounds.append(sin(peak))
    values = sin(KICK)*np.outer(fit["visibility"], bounds)
    return [float(values.min()), float(values.max())]


def run():
    lower, upper, ops = aperture()
    rng = np.random.default_rng(SEED)
    panels, weights = {}, {}
    for stock, spectrum in (("lower", lower), ("upper", upper), ("translated", lower),
                            ("half_gain", lower)):
        records = []
        for tau, wait in PULSES:
            banks = []
            for kick in (-KICK, KICK):
                action = tau/2 if stock == "half_gain" else tau
                arrival = flight(spectrum, action, wait, kick, stock == "translated")
                p = (arrival.mean(axis=1, keepdims=True).T if stock == "upper"
                     else registered(ops, arrival))
                banks.append(rng.multinomial(SHOTS, p.ravel()).reshape(p.shape).tolist())
            records.append(dict(exposure=tau, wait=wait, counts=banks,
                                contrast=difference(banks).tolist()))
        panels[stock] = records
        weights[stock] = weigh(records[0]["counts"], records[1]["counts"])
        for row in records[2:]:
            duration = row["exposure"]*(1 if row["wait"] is None else 2)
            row["parked_prediction"] = frozen(weights[stock], duration)
    ratio = np.array(weights["lower"]["mass"])/weights["upper"]["mass"][::-1]
    return dict(seed=SEED, shots=SHOTS, radius=EPS, panels=panels,
                fits=weights, ratio=ratio.tolist())


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
