"""Distinguish a changed addition price from the same motion of a loaded arm."""

from itertools import product
from math import asin, atan2, pi, sqrt

import numpy as np
from scipy.sparse import diags

from ...dynamics import PHASE_DENOMINATOR
from ..active_recoil import compensation, meters
from ..matched_supply.rail import Rail
from ..pair_guide import plan as meter_plan
from ..port_motion import handover, ports
from . import circuit, plan, reader, reversal, training

SEED = 1579
SETTINGS = tuple(product((0, 1), repeat=2))


def engage(h, setting):
    """The extra neutral supply ends high on occupancy and low on vacancy."""
    if setting not in SETTINGS:
        raise ValueError("Invalid rail choice")
    high, low = Rail(1).states
    delta = (high.cost-low.cost)/PHASE_DENOMINATOR
    return h+diags(delta*np.tile(np.repeat(setting, 24), plan.SIZE))


def clock(guide, y, q, rng, *, middle=True, slip=0.):
    """Split one charge. The unobserved partner and all occupied columns persist."""
    index = int(np.argmax(abs(np.fft.fft(circuit.plane(q)))))
    u = guide.waves[1, index]
    collect = meters.Z @ u[24:] if middle else u[:24]
    live = np.column_stack((collect[:, 24:], collect[:, :24] @ y/sqrt(2)))
    park = np.column_stack((np.zeros((24, 24)), np.exp(1j*slip)*y/sqrt(2)))
    # coincidence applies the middle tip sign to its second argument.
    counts = circuit.coincidence(np.vstack((live, meters.Z @ park)), 0.)[1:]
    return rng.binomial(plan.TRIALS, counts).tolist()


def lag(clicks, *, wave=None):
    """Use only the two binary counts and, on a moving arm, the measured launch."""
    x, y = 24*(2*reader.rates(clicks, (2,))-1)
    z = complex(x, y)
    error = sqrt(2)*plan.RADIUS
    if abs(z) <= error:
        raise ValueError("Unresolved reference phase")
    radius = asin(error/abs(z))
    if wave is not None:
        d = 1-np.exp(1j*reader.pitch(wave))
        if not abs(d):
            raise ValueError("No reference transfer")
        z *= 1j/d
    centre = -atan2(z.imag, z.real)
    if abs(centre)+radius >= pi:
        raise ValueError("Reference phase crosses the branch cut")
    return [centre-radius, centre+radius]


def restore(motion, clicks):
    w = lag(clicks, wave=motion["launch"])
    m = motion["fit"]["price"]
    return dict(mean=w, price=[x+y for x, y in zip(w, m, strict=True)])


def work(side, y, setting, rng, cal):
    """Observe the donor just after activation. Read the additional rail separately."""
    links = ports.links(3 if side else -3)
    direct = compensation.meter(links, y, 1, rng, cal)
    rail = Rail(1)
    end = rail.states[0 if setting[0] else 1]
    high = int(rng.binomial(plan.TRIALS, int(end.stocks[0] == 5)))
    rate = high/plan.TRIALS
    total = [v+9*z*np.clip(rate+sign*plan.ERROR, 0, 1) for v, z, sign in
             zip(direct["work"], cal["unit"], (-1, 1), strict=True)]
    return dict(contact=direct, high=high, total=total)


def ledger(guide, y):
    """Switch on the complete guide from compensated parking, then switch it off."""
    h = guide.h[:48, :48].toarray()
    blank = plan.SIZE*np.trace(h[24:, 24:]).real
    added = handover.mean(h[:24, :24], y)
    # The middle is initially full. Trace one evolved B source and translate it.
    evolved = guide.pulse[1].reshape(48*plan.SIZE, 48)
    returned = np.sum((evolved.conj()*(guide.h @ evolved)).real, axis=0)
    if abs(blank-plan.SIZE*sum(returned[24:])) > 1e-8:
        raise ValueError("Missing background work")
    # Use the measured training wave's uniform modulus. The mean is independent of q.
    u = guide.waves[1, plan.TRAIN_MODE, :, :24] @ y
    mode = np.kron(circuit.plane(2*pi*plan.TRAIN_MODE/plan.SIZE)[:, None], u)
    recovered = float(np.vdot(mode, guide.h @ mode).real)
    if abs(recovered-added) > 1e-9:
        raise ValueError("Missing charge work")
    return dict(blank=float(blank), added=added, split=added/2, returned=recovered)


def run():
    step = circuit.tag_step()
    rows = []
    for side, y, _ in training.source():
        base = circuit.route(side)
        for k, setting in enumerate(SETTINGS):
            guide = circuit.Release(engage(base, setting))
            # Each supply setting uses separate draws on the same measurement plan.
            rng = np.random.default_rng(SEED+4*side+k)
            tag = circuit.tag_calibration(step, rng)
            v, launch = circuit.launch(plan.TRAIN_MODE, rng)
            q = reader.pitch(launch)
            terminal = guide.terminal(plan.TRAIN_STOP, y, v, q, rng)
            fit = reader.infer(tag, launch, terminal)
            motion = dict(tag=tag, launch=launch, terminal=terminal, fit=fit)
            moving = clock(guide, y, q, rng)
            corrected = restore(motion, moving)
            wrong = clock(guide, y, q, rng, slip=pi/12)
            other = np.random.default_rng(reversal.SEED+4*side+k)
            pair = reversal.collect(guide, y, launch, other)
            result = reversal.infer(tag, launch, pair)
            drift = reversal.collect(guide, y, launch, other, drift=pi/10)
            pilot = reversal.pilot(y, other, pi/10)
            repaired = reversal.infer(tag, launch, drift, pilot)
            # Independent readings on uniform and isolated copies.
            stationary = clock(guide, y, 0., rng, middle=False)
            bill = work(side, y, setting, rng, meter_plan.calibrate())
            rows.append(dict(side=side, setting=setting, motion=motion, moving=moving,
                             corrected=corrected, shifted=wrong, false_price=restore(motion, wrong),
                             stationary=stationary, delay=lag(stationary), bill=bill,
                             switches=ledger(guide, y), pair=pair, reversal=result,
                             drift=drift, drift_fit=reversal.infer(tag, launch, drift),
                             pilot=pilot, repaired=repaired))
    return dict(seed=SEED, rows=rows)
