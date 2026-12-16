"""Identify the work-selected line by timing, a cut, two turns and a two-arm comparison."""

from math import asin, cos, sin, sqrt

import numpy as np

from ... import guide
from ..packet import rotation
from . import HELD, bench, reader

WORD = HELD[2]
WAIT = 3


def records(array, rng, side):
    p, weight, energy, rest, _ = bench.bands(array, WORD, "common")
    loss = energy+side*array.fee
    if np.min(np.diff(np.sort(loss.ravel()))) <= 2*bench.WIDTH:
        raise ValueError("Overlapping store supports need a coherence calculation")
    mass = weight*(1+rest/energy)/2*bench.meter(loss)[0]
    admitted = np.sum(mass)
    # Opposite direction and conjugate normal phase for a vacancy.
    delayed = np.sum(mass*np.exp(1j*(p[:, None]*array.separation-WAIT*loss)))
    q = side*guide.CHARGE_THIRDS[5]
    cut = [admitted*sin(((f+q)**2-f**2)/guide.PHASE_DENOMINATOR) for f in (1, -1)]
    order = rotation.order(rotation.axes(bench.DEPTH))
    minus = admitted*(1-order)/2
    # In two copies, disjoint work packets remove all inter-line coherence.
    # The same projection on opposite input spins gives orthogonal outputs.
    pairs = admitted**2
    equal = (pairs+np.sum(mass**2))/2
    rates = [admitted, delayed.real, delayed.imag, *cut, minus, admitted/2,
             pairs, equal, pairs/2]
    return bench.sample(rng, rates)


def infer(data, frame, fitted):
    rates = reader.mean(data, (10,))
    success, x, y, plus, minus, turn, erased, both, equal, opposite = rates
    phase1 = reader.ratio(plus, success)
    phase2 = reader.ratio(minus, success)
    charge = (27*(asin(phase1[0])-asin(phase2[1])),
              27*(asin(phase1[1])-asin(phase2[0])))
    p, _ = reader.kinetic(frame, WORD)
    bill = reader.predict(frame, fitted, WORD)[0]
    angle = p*frame["separation"]-WAIT*sum(bill)/2
    centre = complex(cos(angle), sin(angle))
    error = reader.ERROR
    # Compare both quadratures together. The price fit includes dispersion drift.
    width = ((sqrt(2)+1)*error+(success+error)*WAIT*((bill[1]-bill[0])/2+reader.DRIFT))
    delta = abs(complex(x, y)-centre*success)
    # A single isolated pole can lose at most the off-line probability on mixing.
    noise = 2*error+2e-9
    return dict(charge=charge, signal=success, joint=both,
                delay_error=delta, delay_width=width, timed=bool(delta <= width),
                rotation=bool(abs(turn-success) <= 2*error and abs(erased-success/2) <= 1.5*error
                              and turn-erased > 2*error),
                split=bool(abs(both-success**2) <= error*(1+2*success+error)
                           and abs(equal-both) <= noise and abs(opposite-both/2) <= 1.5*error
                           and equal-opposite > 2*error))
