"""One emitted charge through a matched supply. Train without work or rest data."""

from math import sqrt

import numpy as np

from ..active_recoil import bank
from ..port_crossings import occupied
from ..port_motion import handover
from . import circuit, plan, reader


def source(drop=plan.DROP):
    law = occupied.Launch()
    emitted = law.emit(drop)[1]
    for side in range(2):
        device = bank.Bank(side)
        raw, flags = device.inputs(emitted, law)
        swap = handover.SWAP @ raw
        plus, minus = (raw+swap)/2, (raw-swap)/2
        keep, refuse = (float(np.linalg.norm(x)**2) for x in (plus, minus))
        yield side, plus/sqrt(keep), dict(emitted=float(np.linalg.norm(emitted)**2),
                                         flags=flags, keep=keep, refuse=refuse)


def train(side, y, step, guide, *, phase=0.):
    tag = circuit.tag_calibration(step, np.random.default_rng(plan.NEUTRAL+side))
    rng = np.random.default_rng(plan.TRAIN+side)
    v, clicks = circuit.launch(plan.TRAIN_MODE, rng)
    q = reader.pitch(clicks)
    hits = guide.terminal(plan.TRAIN_STOP, y, v, q, rng, phase=phase)
    fit = reader.infer(tag, clicks, hits)
    packet = reader.packet(fit)
    return dict(tag=tag, launch=clicks, terminal=hits, fit=fit, packet=packet,
                forecast=reader.arrivals(packet))
