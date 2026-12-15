"""Calibrate with one input. Hold out every joint arrival on two junctions."""

from itertools import product
from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..charged_words.words import group
from . import junction, turns

EDGES = ((0, 3), (0, 1), (0, 2), (3, 4), (3, 5))
LOAD = {0: 0, 1: 5, 2: 5, 3: 0, 4: 5, 5: 0}
STOPS = (6, 12, 24, 48)


def one(ports):
    """Match the direct whole swap and the same transfer with the crossing record."""
    v, _ = group().prepare(1)
    rates = []
    for k in range(3):
        row = []
        for pair in product((0, 3), repeat=2):
            initial = list(pair)
            initial.insert(k, 0)
            final = list(initial)
            final[k] -= 3
            p = junction.translation(k, initial, final, ports)
            row.append(float(np.linalg.norm(v+v[np.argsort(p)])**2/4))
        rates.append(row)
    return np.array(rates)


def infer(rates, error):
    p = np.asarray(rates)
    if (p.shape != (3, 4) or not np.all((-error <= p) & (p <= 1+error))
            or not 0 < error < .1 or np.min(abs(p-.5)) <= error):
        raise ValueError("A central return is unresolved")
    # Conditioned on the recorded chart and a central eigeninput, only ±1 occur.
    return np.where(p > .5, 1, -1)


def predict(signs):
    """Use the twelve measured signs, known wiring and one-edge v4 amplitudes."""
    s = Sector(EDGES, LOAD, [0]*5)
    v = s.launch()
    rows = []
    for n in range(1, max(STOPS)+1):
        for k in s.layers[(n-1) % len(s.layers)]:
            # Price all fields separately at the end of the layer, so remove
            # the terminal electric phase from each active two-seat calculation.
            out = v.copy()
            for i, j in enumerate(s.swaps[k]):
                if i >= j:
                    continue
                a, b = EDGES[k]
                f = s.fluxes[i]
                local = Sector([(a, b)], {x: s.words[i][x] for x in (a, b)}, [f[k]])
                u = expm(-1j*local.hamiltonian)
                u *= np.exp(1j*local.electric)[:, None]
                sign = 1
                for hub in (a, b):
                    if hub in (0, 3):
                        slots = [j for j, edge in enumerate(EDGES) if hub in edge]
                        slot = slots.index(k)
                        left, right = [f[j] % 2 for j in slots if j != k]
                        sign *= signs[slot, 2*left+right]
                u[0, 1] *= sign
                u[1, 0] *= sign
                out[[i, j]] = u @ v[[i, j]]
            v = out
        v *= np.exp(-1j*s.electric)
        if n in STOPS:
            rows.append(abs(v)**2)
    return np.array(rows)


def run(trials=200_000, seed=613, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    calibration = one(turns.sparse())
    cal_hits = rng.binomial(trials, np.clip(calibration, 0, 1))
    count = calibration.size+len(STOPS)*20
    error = sqrt(log(2*count/risk)/(2*trials))+1e-10
    fit = infer(cal_hits/trials, error)
    prediction = predict(fit)
    held = turns.Release(EDGES, LOAD, [0]*5)
    if len(held.words) != 20:
        raise ValueError("Missing occupied subsets")
    base = Sector(EDGES, LOAD, [0]*5)
    rates = np.array([abs(held.evolve(n))**2 for n in STOPS])
    control = np.array([abs(base.evolve(n))**2 for n in STOPS])
    hits = np.array([rng.multinomial(trials, p/p.sum()) for p in rates])
    return dict(seed=seed, risk=risk, trials=trials, error=error, stops=STOPS,
                calibration=cal_hits.tolist(), prediction=prediction.tolist(),
                words=held.words, rates=rates.tolist(), control=control.tolist(),
                hits=hits.tolist(), residual=float(np.max(abs(prediction-rates))),
                contrast=(abs(rates-control).sum(axis=1)/2).tolist())
