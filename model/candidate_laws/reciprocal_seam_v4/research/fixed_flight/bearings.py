"""Infer a price from a pair of angular rates and an independent transit calibration."""

from math import asin, sqrt

import numpy as np
from scipy.linalg import expm

from ..active_recoil import compensation
from ..pair_guide import plan as meter_plan
from ..port_crossings import transport
from ..port_motion import ports
from . import arrival, circuit, parking, plan, reader, training

SEED = 1621


def forecast(tag, counts):
    """No clock, charge, power setting, donor price or hidden angle enters."""
    k = np.asarray(counts)
    if (k.shape != (12, 2) or k.dtype.kind not in "iu"
            or k.min() < 0 or k.max() > arrival.TRIALS):
        raise ValueError("Invalid bearing counts")
    v = (k[:, 1].astype(float)-k[:, 0])/arrival.TRIALS
    p, q = sorted(v)[-1:-3:-1]
    eps = 2*arrival.ERROR+1e-5
    if p-q <= 2*eps or q <= eps:
        raise ValueError("Unresolved peak or runner-up")
    ratio = [1-sqrt((q+eps)/(p-eps)), 1-sqrt((q-eps)/(p+eps))]
    price = np.multiply(ratio, reader.speed(tag))
    return dict(peak=float(p), second=float(q), ratio=ratio, price=price.tolist())


def dimer(links, scale, rng):
    """A single matched edge runs for five counts to measure the local contact gain."""
    u = links[0, 1]
    h = circuit.RATE*scale*np.array([[1., -u], [-u.conjugate(), 1.]])/5
    p = abs(expm(-5j*h)[1, 0])**2
    k = int(rng.binomial(plan.TRIALS, p))
    gain = [asin(sqrt(k/plan.TRIALS+s*plan.ERROR)) for s in (-1, 1)]
    return dict(clicks=k, gain=gain)


def run():
    rng = np.random.default_rng(SEED)
    step = circuit.tag_step()
    axes = np.hstack((np.eye(12), np.eye(12)))/sqrt(2)
    rows = []
    for drop, face in ((0, 5), (162, 3)):
        for side, raw, flags in training.source(drop):
            links = ports.links(3 if side else -3)
            y = transport.turns(links)[transport.facing(face)] @ raw
            for scale in (1., .5):
                guide = circuit.Release(circuit.route(side, scale=scale))
                a, x = arrival.receiver(guide, y)
                k = [arrival.difference(rng, u @ a @ u.T, u @ x @ u.T)["clicks"]
                     for u in np.split(axes, 12)]
                tag = circuit.tag_calibration(step, rng)
                predicted = forecast(tag, k)
                # The charge's delay, local gain and motion play no part in the forecast.
                delay = parking.clock(guide, y, 0., rng, middle=False)
                edge = dimer(links, scale, rng)
                cal = dict(unit=meter_plan.calibrate()["unit"], gain=edge["gain"])
                work = compensation.meter(links, y, 1, rng, cal)
                v, launch = circuit.launch(plan.TRAIN_MODE, rng)
                terminal = guide.terminal(plan.TRAIN_STOP, y, v, reader.pitch(launch), rng)
                motion = reader.infer(tag, launch, terminal)
                rows.append(dict(drop=drop, face=face, side=side, scale=scale,
                                 keep=flags["keep"], refuse=flags["refuse"], tag=tag, clicks=k,
                                 prediction=predicted, delay=delay, clock=parking.lag(delay),
                                 edge=edge, work=work, launch=launch, terminal=terminal, fit=motion))
    return dict(seed=SEED, rows=rows)
