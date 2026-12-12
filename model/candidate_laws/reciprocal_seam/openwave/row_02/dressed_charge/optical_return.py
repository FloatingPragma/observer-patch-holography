"""Light on the restored hexagon. The counter reads one reciprocal seam."""

from cmath import exp
from fractions import Fraction as F
from math import acos, log, sqrt
import json

import numpy as np

from ....electric import swap_term
from . import alternating_source as source, native_arm, neutral_clock

A, B, C = source.PATH[32:35]
LOOP = (1318, A, B, C, 1316, 1319)
RIM = tuple(zip(LOOP, LOOP[1:]+LOOP[:1]))
H = F(1, 3)
KAPPA = 18
LAMBDA = 6*(1+F(1, 2559))
A2 = H**2*LAMBDA
THETA = acos(1-A2/2)
OMEGA = sqrt(LAMBDA*(1-A2/4))
NU = THETA/float(H)
CASES = ((0, 0), (1, -1), (1, 1), (4, -1), (4, 1))
COPIES = 2**23


def stationary(site, tag=source.L):
    """Minimum longitudinal energy and outward reading at B towards C."""
    path, arms = source.source()
    word = source.preparation(path, arms)
    word.update(dict.fromkeys(path, source.U))
    if tag == 6:
        word[path[0]] = 0
    word[site] = tag
    raw = source.field(source.links(path, arms), word)
    r = sum(raw.get((i, j), 0)-raw.get((j, i), 0) for i, j in RIM)
    cost = (sum(x*x for x in raw.values())-F(r*r, 6))/(2*KAPPA)
    return cost, raw[B, C]-F(r, 6), r


def threshold():
    chart = neutral_clock.optical_chart("hexagon")
    inside = chart.curl[chart.areas.index(1)]
    if ({chart.seams[i] for i in inside} != {tuple(sorted(e)) for e in RIM}
            or sum(6/area for area in chart.areas) != LAMBDA):
        raise ValueError("The timed loop or its face areas changed")
    costs = [stationary(j)[0] for j in source.PATH]
    span = max(costs)-min(costs)
    # Strictly separate even a further 1/24 of available energy.
    if LAMBDA*(1-A2/4) <= (span+2+F(1, 24))**2:
        raise ValueError("Insufficient spectral separation")
    return dict(minimum=str(min(costs)), maximum=str(max(costs)), span=str(span),
                generator_gap=NU-2-float(span), quadratic_gap=OMEGA-2-float(span))


def advance(x, y):
    """One free step on the projected electric excess x per oriented link."""
    y -= H*LAMBDA*x
    return x+H*y, y


def pulse(delay, direction, tag=source.L):
    """Force A to B. Optionally exchange back (-1) or continue to C (+1)."""
    if (delay, direction) not in CASES or tag not in (source.L, 6):
        raise ValueError("Expected a registered pulse and launch")
    x = F(swap_term(tag, source.U).flux, 6)
    y = F(0)
    for _ in range(delay):
        x, y = advance(x, y)
    if direction:
        order = (tag, source.U) if direction > 0 else (source.U, tag)
        x += F(swap_term(*order).flux, 6)
    final = {0: B, -1: A, 1: C}[direction]
    base = stationary(final, tag)[1]
    readings = []
    for _ in range(3):
        x, y = advance(x, y)
        readings.append(x)
    return base, tuple(readings)


def readout(x, y, error=0):
    """First two readings give the excess and a prediction of the third."""
    energy = (x*y+(x-y)**2/A2)/6
    radius = error*(abs(x)+abs(y)+error+4*(abs(x-y)+error)/A2)/6
    return energy, radius, (2-A2)*y-x


def overlap(delay):
    """Inner product of hold with return for one coherent local switch."""
    change = float(stationary(B)[0]-stationary(A)[0])
    occupation = F(swap_term(source.L, source.U).flux**2, 12*KAPPA)/OMEGA
    return exp(-1j*float(H)*delay*change + occupation*(exp(-1j*delay*THETA)-1))


def change_control():
    """Compare a relaxed charge-change preparation with the actual loading pulses."""
    path, _ = native_arm.source()
    edges, _, original, _, _ = native_arm.plan()
    first, second = native_arm.launches()
    minima = []
    for site in (A, B):
        labels = {**first.labels, **dict.fromkeys(path, source.U), site: source.L}
        raw = native_arm.cuts(edges, original, labels)
        r = sum(raw.get((i, j), 0)-raw.get((j, i), 0) for i, j in RIM)
        minima.append((sum(x*x for x in raw.values())-F(r*r, 6))/(2*KAPPA))
    change = minima[1]-minima[0]
    kick = F(swap_term(source.L, source.U).flux, 6)
    work = kick**2/6
    ready = []
    for launch in (first, second):
        x = y = F(0)
        for record, _ in launch.steps:
            if record:
                i, j, before, after = record
                sign = int((i, j) in RIM)-int((j, i) in RIM)
                x += sign*F(after-before, 6)
            x, y = advance(x, y)
        # One alignment booking to index 1 and 31 bridge hops to A.
        for _ in range(path.index(A)):
            x, y = advance(x, y)
        ready.append((x, y))
    if ready[0] != ready[1]:
        raise ValueError("The charged launch left a distinguishing loop record")
    initial = (x*x+y*y/LAMBDA-H*x*y)/6
    return dict(minima=list(map(str, minima)), relaxed_change=str(change+work),
                rotation_change=float(change)+float(work)*NU/OMEGA,
                retained_initial=float(initial),
                retained_change=float(change+work+kick*(2*x-H*y)/6))


def run():
    source.verify(*source.source())
    bounds = threshold()
    rng = np.random.default_rng(50175016)
    sigma = sqrt(KAPPA*float(LAMBDA)/(12*OMEGA*COPIES))
    # Two independent sample means per difference. Split .01 over both readers.
    radius = 2*sigma*sqrt(log(6*len(CASES)/.005))
    complex_radius = 2*sqrt(log(8/.005)/COPIES)
    trials = []
    for delay, direction in CASES:
        ref, exact = pulse(delay, direction)
        if (ref, exact) != pulse(delay, direction, 6):
            raise ValueError("The two load preparations have different electric records")
        signal = rng.normal(float(ref)+np.array(exact, float), sigma)
        idle = rng.normal(float(ref), sigma, 3)
        x, y, z = signal-idle
        q, dq, prediction = readout(x, y, radius)
        trial = dict(delay=delay, direction=direction, baseline=str(ref),
                     mean_excess=list(map(float, exact)), law=str(readout(*exact[:2])[0]),
                     signal=signal.tolist(), idle=idle.tolist(),
                     interval=[float(q-dq), float(q+dq)], held_error=float(z-prediction))
        if direction == -1:
            law = overlap(delay)
            draws = rng.binomial(COPIES, (1+np.array([law.real, law.imag]))/2)
            observed = complex(*(2*draws/COPIES-1))
            trial.update(sign_counts=draws.tolist(), visibility=abs(observed),
                         predicted_visibility=exp(-q/(2*OMEGA)).real, phase=float(np.angle(observed)))
        trials.append(trial)
    return dict(threshold=bounds, change_control=change_control(), copies=COPIES, seam_radius=radius,
                complex_radius=complex_radius, nu=NU, omega=OMEGA, trials=trials)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
