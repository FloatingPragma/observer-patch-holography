"""Check the depth sum by propagating weighted face averages on the screen."""

import json

import numpy as np
from scipy.sparse import diags, eye

from . import readout as q
from ..pair_source import pulse


def kernels(chart, readers):
    """Four policies for weighting screen comparisons at successive iterations."""
    curl, area = pulse.faces(chart)
    load = q.sf.H * (diags(1/np.sqrt(area)) @ curl.T)
    step = (eye(chart.faces) - load @ load.T/2).tocsr()
    projected = load @ readers.transpose(1, 0, 2).reshape(len(chart.seams), -1)
    here = projected.copy()
    # Hard walls at depth ±129 kill trajectories that cross the boundary.
    depth = np.zeros(257)
    depth[128] = 1.
    memory = 1.
    results = np.zeros((4, projected.shape[1]))
    for j in range(q.TERMS):
        next_step = step @ here
        even = (projected*here).sum(axis=0)
        results[0] += even+(projected*next_step).sum(axis=0)
        results[1] += memory*even
        results[2] += memory**2*even
        results[3] += depth[128]*even
        here = step @ next_step
        memory *= (2*j+1)/(2*j+2)
        for _ in range(2):
            new = np.zeros_like(depth)
            new[:-1] += depth[1:]/2
            new[1:] += depth[:-1]/2
            depth = new
    return results.reshape(4, 2, len(q.LINKS)).transpose(0, 2, 1)


def changes(modes, phase):
    """A different occupation on the same shears and a faster shear pair."""
    tone = 1-phase.real
    hot = (modes**2) @ (1+2*tone)
    # Increase both shear sizes by sqrt(5)/2 at fixed bracket, so k stays fixed.
    power = np.sqrt((1-tone/2)/(1-5*tone/8))
    fast = modes[:, 0]**2 * power
    faster = np.stack((fast.sum(axis=1), fast @ (1-5*tone/4)**2), axis=-1)
    return hot, faster


if __name__ == "__main__":
    chart, _, readers, _ = q.experiment()
    for name, pair in zip(("flat", "memory", "two", "walls"),
                          kernels(chart, readers), strict=True):
        print(name, json.dumps((pair[:, 1]/pair[:, 0]).tolist()))
    for name, pair in zip(("occupation", "faster"),
                          changes(*q.instrument(chart, readers)), strict=True):
        print(name, json.dumps((pair[:, 1]/pair[:, 0]).tolist()))
