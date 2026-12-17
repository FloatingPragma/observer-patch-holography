"""Distinguish a static extension from coupling to another propagation channel."""

import json
from math import cos, pi, sin

import numpy as np

from . import readout as q
from ..pair_source import pulse

LAYERS = 7


def bound(u, v, second, tolerance=0.):
    """Allow a uniform absolute error in the reported first and second writes."""
    if tolerance < 0:
        raise ValueError("Negative tolerance")
    # Use just the two faces around the written edge. Unseen entries only add squares.
    first_home = (u*(2*v-u)).sum(axis=0)
    minimal = np.maximum(0, abs(v)-tolerance/2)
    return .5 + (first_home+second+2*tolerance)/4 - (minimal**2).sum(axis=0)


def extended(chart, u):
    """Explicit local field propagator on seven copies, with one active layer."""
    curl, area = pulse.faces(chart)
    a, b = cos(pi/12), sin(pi/12)
    field = np.zeros((*u.shape, LAYERS))
    field[:, :, 0] = u
    flux = np.zeros((chart.faces, u.shape[1], LAYERS))
    for step in (1, 2):
        inward = a*field - b*np.roll(field, -1, axis=2)
        flux -= q.sf.H*(curl.T @ inward.reshape(len(u), -1)).reshape(flux.shape)
        outward = a*flux - b*np.roll(flux, 1, axis=2)
        field += q.sf.H*(curl @ (outward.reshape(chart.faces, -1)
                                  /area[:, None])).reshape(field.shape)
        if step == 1:
            same = (u+field[:, :, 0])/2
            outside = (field[:, :, 1:]**2).sum(axis=(0, 2))/4
    return same, outside, (u*field[:, :, 0]).sum(axis=0)


def compare(chart, readers, returns):
    u, v = readers
    seen, outside, second = extended(chart, u)
    return dict(first_error=float(abs(v-seen).max()),
                support=np.count_nonzero(v, axis=0).tolist(),
                free_second=returns[2].tolist(), coupled_second=second.tolist(),
                invisible_limit=bound(u, v, returns[2]).tolist(),
                coupled_limit=bound(u, seen, second).tolist(),
                outside_square=outside.tolist(),
                upper_at_one_per_mille=bound(u, v, returns[2], .001).tolist())


if __name__ == "__main__":
    chart, _, readers, returns = q.experiment()
    print(json.dumps(compare(chart, readers, returns), indent=2, allow_nan=False))
