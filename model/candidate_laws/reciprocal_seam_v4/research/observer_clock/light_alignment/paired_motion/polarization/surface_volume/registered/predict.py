"""Infer a rest term on one face and predict the two other arrival times."""

import json
from math import factorial

import numpy as np
from numpy.polynomial import Polynomial

from .... import survey
from ....bulk import repeat
from . import crossing

CAP = .035


def neutral(axis):
    """Fourier-free massless response and its first convolution, in travel units."""
    a = crossing.RADII[axis]
    t = crossing.TIMES[axis]
    # Antiderivative of x times the normalized ball overlap.
    poly = Polynomial([0., 0., .5, -1/(4*a), 0., 1/(80*a**3)])
    r = Polynomial([0., 1.])
    f = grad = time = total = change = 0.
    for sign, lo, hi in ((-1, 1-2*a, min(1., t)), (1, 1., t)):
        if hi <= lo:
            continue
        shell = poly(2*a)-poly(sign*(r-1))
        term = (r*shell).integ()
        derivative = (-r*shell.deriv()).integ()
        total += term(hi)-term(lo)
        change += derivative(hi)-derivative(lo)
        f = shell(hi)
        time = shell.deriv()(hi)
        grad = -time
    return np.array([[f/2, total/4], [time/2, t*f/4],
                     [(f-grad)/2, (total-change)/4]])


def infer(counts):
    """No contact price, predicted frequency or terminal split enters the inversion."""
    observations = -crossing.contrast(counts)
    if observations.shape != (2,) or min(observations) <= 2*crossing.PAD:
        raise ValueError("Unresolved resting components")
    (wave, tail), *_ = neutral(0)
    pad = 2*crossing.PAD+CAP**5/factorial(5)
    ranges = np.array([0., CAP])
    for _ in range(5):
        sides = np.array([-1., 1.])
        den = wave-ranges**2*tail
        if min(den) <= 0:
            raise ValueError("Indeterminate calibration")
        box = (observations[:, None]+sides*pad)/den
        norms = np.linalg.norm(box, axis=0)
        ranges = np.array([max(ranges[0], norms[0]), min(ranges[1], norms[1])])
        if ranges[0] > ranges[1]:
            raise ValueError("Outside calibrated range")
    return dict(magnitude=ranges, components=box)


def forecast(axis, fit):
    t = crossing.TIMES[axis]
    corners = fit["magnitude"]**2
    rows = neutral(axis)
    intervals = rows[:, :1]-rows[:, 1:]*corners
    scalar, turn, normal = intervals
    real = np.array([turn, turn, turn+normal, turn-normal])
    imag = -fit["components"]*scalar
    pad = 2*crossing.PAD
    return dict(real=real.mean(axis=1), imaginary=imag.mean(axis=1),
                radius=np.ptp(real, axis=1)/2+pad+(t*CAP)**4/factorial(4),
                imaginary_radius=np.ptp(imag, axis=1)/2+pad+(t*CAP)**5/factorial(5))


def run():
    data = survey.recover()
    homes = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        geometry = crossing.faces(data, i == 0)
        probe = crossing.signal(0, crossing.emulator(pattern))
        rng = np.random.default_rng([2026120202, home, 31])
        hits = crossing.draw(rng, probe[:2].imag)
        estimate = infer(hits)
        homes[home] = dict(faces=geometry, counts=hits, fit=estimate,
                           held=[forecast(axis, estimate) for axis in range(3)])
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                trials=crossing.SHOTS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
