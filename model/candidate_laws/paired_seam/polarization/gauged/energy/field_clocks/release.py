"""Remove the checks on the second face. Which predictions survive?"""

from math import sqrt

import numpy as np

from .....reader import Band
from ...law import prices
from ...timing.reader import overlap, ratio
from ..settling.movement.preparation import check_domain
from ..settling.phase import counts
from ..settling.words import FULL
from .apparatus import envelopes, prepare, rates
from .law import MATCHED, faces
from .motion import READ_ERROR, compare, forecast, leakage, trial_count
from .reader import POWER, change, matrix


def bare(length):
    shift = np.roll(np.eye(13), 1, axis=0)
    return length*np.diag(prices())-(shift+shift.T)/2


def joint(net, final, repair, probe, source):
    """Both faces remain active. Count the joining edges from the contact lists."""
    r = check_domain(net, final, repair)
    if (probe, source) != faces(net)[:2]:
        raise ValueError("Need the adjacent disjoint faces in the comparison")
    links = sum(len(set(net.neighbours[x]).intersection(source)) for x in probe)
    p, q = bare(len(probe)), bare(len(source))
    h = repair.coupling
    scale = 1+2*h*r*FULL
    return (scale*(np.kron(p, np.eye(13))+np.kron(np.eye(13), q))
            -h*links/(3*len(probe)*len(source))*np.kron(p, q))


def labels(p):
    """Pure source comparisons, including a change of relative phase."""
    v = np.eye(13)
    return {"narrow": v[3], "positive": sqrt(1-p)*v[0]+sqrt(p)*v[6],
            "negative": sqrt(1-p)*v[0]-sqrt(p)*v[6]}


def signals(h, t, p):
    """Score only the first loop. Nobody reads the source or selects a final word."""
    e, u = np.linalg.eigh(h)
    if (t <= 0 or t > 410 or abs(e).max() > 260
            or np.linalg.norm(u.T @ u-np.eye(len(e))) > 1e-12
            or np.linalg.norm(h @ u-u*e) > 1e-10):
        raise ArithmeticError("Unresolved joint evolution")
    wave = (np.eye(13)[0]+np.eye(13)[4])/np.sqrt(2)
    result = {}
    for name, state in labels(p).items():
        y = u @ (np.exp(-1j*e*t)*(u.T @ np.kron(wave, state)))
        y = y.reshape(13, 13)
        z = 2*np.vdot(y[0], y[4])
        result[name] = [float(z.real), float(z.imag)]
    return result


def weight(face, matter):
    """Choose the mixing probability from one local change without prices."""
    def difference(x, u):
        key = x, 6, "base", -1, -1
        return matter[0][key]-matter[u][key]

    resolved = [x for x in face if difference(x, 6).low > 0]
    if len(resolved) != 1:
        raise ValueError("Need one distinct witness for the source calibration")
    x, = resolved
    fraction = ratio(difference(x, 3), difference(x, 6))
    if not 0 < fraction.low <= fraction.high < 1:
        raise ValueError("The target is not bracketed by the two preparations")
    return x, fraction


def broaden(data, width):
    return [Band(max(-1., a.low-width), min(1., a.high+width)) for a in data]


def predict(face, early, matter, earlier_field, ticks, n):
    x, interval = weight(face, matter)
    p = round(2**39*sum(interval))/2**40
    # Retain the reader's uncertainty separately from the booked controller value.
    phases = {}
    for key in matter[0]:
        phases[key] = matter[0][key].scale(1-p)+matter[6][key].scale(p)
        overlap(phases[key], matter[3][key])
    factors = {u: change(face, early, inputs)["by_slot"][6]["mean"]
               for u, inputs in matter.items()}
    narrow = factors[3]
    wide = factors[0].scale(1-p)+factors[6].scale(p)
    overlap(narrow, wide)
    base = matrix(earlier_field)
    simple = {u: forecast(base.scaled(value), ticks, n) for u, value in factors.items()}
    # A shift changes the second loop label by one. The term linear in
    # the shifts vanishes on all three launches, including both pure sums.
    price = ratio(earlier_field[0, 6], earlier_field[1, 0].scale(-1)).scale(6/len(face))
    spread = ratio(factors[0]-factors[6], price)
    diameter = 2*(np.linalg.norm(base.centre, np.inf)+base.norm_error())
    error = float(.5*(ticks*spread.high*diameter)**2)
    mixture = [a.scale(1-p)+b.scale(p) for a, b in zip(simple[0], simple[6], strict=True)]
    return {"witness": x, "weight": interval, "booked": p, "narrow_rate": narrow,
            "broad_rate": wide, "shift_error": error, "narrow": broaden(simple[3], error),
            "broad": broaden(mixture, error), "equal_rate": forecast(base.scaled(wide), ticks, n)}


def release(net, final, repair):
    face, source, _ = faces(net)
    n = len(final)
    ticks = 4096 if abs(final[0].counter) == 3 else 32768
    old = prepare(net, final, repair, MATCHED, face, source, 0, rates(5), settled=True)
    later = rates(5, True)

    def calibrate(u):
        trial = prepare(net, final, repair, MATCHED, face, source, u, later, settled=True)
        return envelopes(trial.matter)

    matter = {u: calibrate(u) for u in (0, 3, 6)}
    prediction = predict(face, envelopes(old.matter), matter, envelopes(old.field),
                         ticks, n)
    actual = signals(joint(net, final, repair, face, source), ticks*later[0], prediction["booked"])
    # The following intervals cover every fitted detector interval at tolerance.
    width = 2*(READ_ERROR+leakage(n, ticks)+1e-6)
    held = {k: broaden([Band(v, v) for v in row], width) for k, row in actual.items()}
    for key, scores in held.items():
        expected = prediction["narrow" if key == "narrow" else "broad"]
        if compare(expected, scores):
            raise ArithmeticError("The released source falsifies the two-face forecast")
    controls = {k: compare(prediction["equal_rate"], b) for k, b in held.items()}
    means = 2*(POWER+1)*(4*len(old.matter)+len(old.field))
    return {"probe": face, "source": source, "ticks": ticks, "forecast": prediction,
            "held": held, "mean_rate_missed_by": controls, "phase_means": means,
            "phase_shots": counts(means, risk=.005), "per_axis": trial_count()}
