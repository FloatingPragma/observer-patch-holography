"""Independent counts on a kicked blank and the same kick with one additional charge."""

from math import pi

import numpy as np

from ..port_motion import handover
from . import bank, reader


def impulse(h, actual, s, theta):
    """Record each switch to the chosen gain, then the phase work at fixed gain."""
    changed = bank.bridge(h, s)
    turned = actual.copy()
    turned[48:] *= np.exp(1j*theta)
    change = handover.mean(changed-h, actual)
    drive = handover.mean(changed, turned)-handover.mean(changed, actual)
    return turned, dict(bridge=change, kick=drive)


def observe(h, x, y, rng, s, theta=pi, times=reader.TIMES):
    """Read the occupancy of one uniformly chosen B seat. No fitted frequencies enter."""
    e, v = np.linalg.eigh(bank.bridge(h, s))
    take = bank.B.T @ v
    charges = []
    records = []
    for raw in (x, y):
        turned, cost = impulse(h, raw, s, theta)
        charges.append(cost)
        initial = v.conj().T @ turned
        rates = [np.linalg.norm(take @ (np.exp(-1j*e*t)[:, None]*initial))**2/24 for t in times]
        records.append(rates)
    p = np.array([records[0], np.add(*records)])
    return dict(strength=s, counts=rng.binomial(reader.TRIALS, p).tolist(),
                background=charges[0], addition=charges[1])


def resolve(h, x, y, rng, s):
    result = observe(h, x, y, rng, s)
    try:
        result["angle"] = reader.read(result["counts"])
    except ValueError as exc:
        if s != reader.AUDIT[-1] or str(exc) != "Unresolved early angle":
            raise
        result["refusal"] = str(exc)
        second = observe(h, x, y, rng, s, times=[2*t for t in reader.TIMES])
        result["double"] = second["counts"]
        result["angle"] = reader.read(result["counts"], doubled=result["double"])
    return result


def compare(h, x, y, rng):
    first, second = [resolve(h, x, y, rng, s) for s in reader.TRAIN]
    fit = reader.infer(first["angle"], second["angle"])
    expected = reader.predict(fit)
    checks = [resolve(h, x, y, rng, s) for s in reader.AUDIT]
    test = observe(h, x, y, rng, reader.RESERVE, 2*pi/3, reader.STOPS)
    return dict(training=[first, second], fit=fit, checks=checks, expected=expected, test=test)
