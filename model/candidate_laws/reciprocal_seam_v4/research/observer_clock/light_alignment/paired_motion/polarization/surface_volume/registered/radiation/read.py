"""Recover single charges from occupations and short signed seam histories."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import acos, asin, atan2, log, pi, sqrt

import numpy as np

from .........openwave.row_26 import q_action, q_release, rail_flux

TRIALS = 2**44
RISK = 2e-6
ERROR = 2*sqrt(log(2/RISK)/(2*TRIALS))+2e-9
GAIN_ERROR = 1e-6
SETTINGS = (("add", 23, 3), ("hole", 23, 3), ("pair", 11, 2), ("pair", 11, 3))
LOAD = {"add": (1, 0), "hole": (0, -1), "pair": (1, -1)}


def apparatus():
    p, _, panel, _ = q_release.apparatus()
    gates = (panel.edges[1], q_release.CLOCK)
    source = q_action.report()
    if source["manifest"] != p.faces["runs"]["level202-r3000"]:
        raise ValueError("Check common calibration run")
    return p.chart, gates, source, sha256(rail_flux.OUT.read_bytes()).hexdigest()


def calibrate(hits):
    """Bound the phase from real-input counts and check its sign."""
    a, b, y = np.asarray(hits)/TRIALS
    err = ERROR/2
    if not (err < b < a-2*err and a < 1-err and .5+err < y <= 1):
        raise ValueError("Unresolved positive phase")
    low = acos((a-b+2*err)/(a+b))/4
    high = acos((a-b-2*err)/(a+b))/4
    if abs(y-(1+np.sin(2*(low+high)))/2) > err+high-low:
        raise ValueError("Incompatible phase quadrature")
    return (low+high)/2, (high-low)/2


def response(chart, gates, load, stops):
    """First moments from the native field update. No charge spectrum or return fit."""
    if stops not in (1, 2, 3):
        raise ValueError("Only three full local writes are certified")
    signs = LOAD[load]
    electric = defaultdict(Fraction)
    z = [Fraction()] * len(chart.area)
    for edge, sign in zip(gates, signs, strict=True):
        for dart, factor in ((edge, -sign), (edge[::-1], sign)):
            f = chart.index[dart]
            z[f] += Fraction(factor, chart.area[f])
    for _ in range(stops):
        if any(d[::-1] not in chart.index for f, value in enumerate(z)
               if value for d in chart.boundary[f]):
            raise ValueError("Incomplete outward stencil")
        electric, z = q_release.fb.step(chart, (electric, z))
    return [electric[e] for e in gates]


def correction(phase, records, load):
    sign = LOAD[load]
    seen = sum(q*round(float(e), 6) for q, e in zip(sign, records, strict=True))
    s, ds = phase
    return s*seen/2, (ds*abs(seen)+(abs(s)+ds)*sum(map(abs, sign))*GAIN_ERROR)/2


def read(hits):
    """Angle and radius of the disk permitted by two independent binomial rates."""
    counts = np.asarray(hits)
    if counts.shape != (2,) or not np.all((0 <= counts) & (counts <= TRIALS)):
        raise ValueError("Check both analyser counts")
    x, y = 2*counts/TRIALS-1
    radius = sqrt(2)*ERROR
    norm = np.hypot(x, y)
    if norm <= radius or norm > 1+radius:
        raise ValueError("Unresolved or invalid contrast")
    return atan2(y, x), asin(radius/norm), norm


def wrap(x):
    return (x+pi) % (2*pi)-pi


def infer(hits, shift):
    theta, err, contrast = read(hits)
    value = wrap(shift[0]-theta)/4
    allowance = (shift[1]+err)/4
    if abs(value)+allowance >= .25:
        raise ValueError("Outside short frequency branch")
    return dict(energy=value, radius=allowance, visibility=contrast, raw=-theta/4)


def forecast(singles, load, counts, shift):
    keys = ("add", "hole") if load == "pair" else (load,)
    energy = sum(singles[key]["energy"] for key in keys)
    width = sum(singles[key]["radius"] for key in keys)
    return wrap(shift[0]-counts*energy), shift[1]+counts*width
