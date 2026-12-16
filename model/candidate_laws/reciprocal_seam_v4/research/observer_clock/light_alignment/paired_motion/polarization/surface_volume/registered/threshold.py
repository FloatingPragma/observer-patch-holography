"""Bounds on every charged mode, including modes missed by a uniform launch."""

import json

import numpy as np

from .... import survey
from ....bulk import repeat
from .. import continuum
from . import residual

# Digit neighbours in increasing base-L place order.
DIGIT = np.array([[0, 0, 1], [-1, 0, 0], [0, -1, -1]])


def rates(pattern):
    """Undirected conductances from the symmetric part of the transfer."""
    lookup = dict(zip(map(tuple, pattern.directions), pattern.rate, strict=True))
    for step in DIGIT:
        if lookup[tuple(step)] != lookup[tuple(-step)]:
            raise ValueError("Check opposite routes")
    return np.array([lookup[tuple(d)]/2 for d in DIGIT])


def constants(L, weight):
    """Point to mean resistance, and scaled inverse first gap, in one box."""
    if L < 1 or min(weight) <= 0:
        raise ValueError("A positive digit box is required")
    if L == 1:
        return 0., 0.
    k = np.arange(L)
    eig = 4*np.sin(np.pi*k/(2*L))**2
    mark = 2*np.cos(np.pi*(L//2+.5)*k/L)**2
    mark[0] = 1.
    sums = (weight[0]*eig[:, None, None]+weight[1]*eig[None, :, None]
            +weight[2]*eig[None, None, :])
    sums[0, 0, 0] = np.inf
    green = np.sum(mark[:, None, None]*mark[None, :, None]*mark[None, None, :]/sums)
    return green/L**3, 1/(L**3*sums.min())


def floor(price, resistance, spread):
    """Minimize 1/(c m) + (G + D)/s for positive c²+s² = 1."""
    if price <= 0:
        raise ValueError("Use the positive terminal price")
    return ((1/price)**(2/3)+(resistance+spread)**(2/3))**(-1.5)


def run():
    data = survey.recover()
    cuts = [rates(repeat.recover(data, optical)[0]) for optical in (True, False)]
    np.testing.assert_array_equal(*cuts)
    m = 3*continuum.calibration()["fit"]["chi"]
    w = cuts[0]
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                homes=data.homes, digit_weights=w, price=m,
                all_sizes=floor(m, 14/min(w), 1/(4*min(w))),
                finite={L: floor(m, *constants(L, w)) for L in residual.SIZES})


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
