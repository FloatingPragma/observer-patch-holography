"""Spatial gain from two independent numerical subdivisions of the angular chart."""
import json

import numpy as np

from ...unison_loom import facets, relativity as kg
from .. import trial_booking as booking

CHART = 'b33911441a2f460ff9ccb4a896f37a2bc3fc65ab118790fe17bdc36970d32887'


def proposal(level, chart):
    """Continue normalized eigenvalues. No target eigenvalue is an input."""
    a, b = 4.**-4, 4.**-5
    u, v = (np.array(chart[key]['mu']) for key in ('4', '5'))
    t = 4.**-level
    slope = (u-v)/(a-b)
    limit = v-b*slope
    linear = limit+t*slope
    finite = linear+(limit**3/576)*(t-a)*(t-b)

    def gain(mu):
        k = np.sqrt(1.5*t*mu)
        if not np.all((0 < k) & (k < 2/kg.H)):
            raise ValueError('outside sampled band')
        return np.repeat(k, facets.MULTIPLETS)

    return dict(finite=gain(finite), linear=gain(linear), leading=gain(limit))


def chart():
    path = kg.HERE/'facets.json'
    if booking.digest(path) != CHART:
        raise ValueError('different angular data')
    return json.loads(path.read_bytes())


def gains(level, inst):
    data = chart()
    old = data['5']['groups'][f'L{level}']['k']
    return dict(**proposal(level, data),
                round=np.repeat(inst['model']['kg'], [3, 5, 7, 9]),
                facets=np.repeat(old, facets.MULTIPLETS))


def intercept(k):
    first, second = [float(np.mean(k[kg.band(i)])) for i in (1, 2)]
    u, v = (2*np.arcsin(kg.H*np.array([first, second])/2)/kg.H)**2
    return dict(speed2=float((v-u)/4), intercept=float((3*u-v)/2))
