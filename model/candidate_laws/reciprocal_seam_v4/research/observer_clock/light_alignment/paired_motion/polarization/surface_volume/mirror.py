"""Can a reflection preserve tangential travel on the same pair bank?"""

import json

import numpy as np

from ... import survey
from ...bulk import repeat
from .. import transport
from ..rotated_chart import chart
from . import slab, wall


def audit(ports):
    """The inverse attempt must also miss on the other copy at this report."""
    n = len(ports.reports)
    present = ports.targets[:n] < n
    directions = {tuple(d): j for j, d in enumerate(ports.directions)}
    inverse = [directions[tuple(d*[-1, -1, 1])] for d in ports.directions]
    wrong = present ^ present[:, inverse]
    classes = np.unique(present.T, axis=0)
    normal = np.all(ports.directions[:, :2] == 0, axis=1)
    edges = int(present.sum()//2)
    kept = int(present[:, normal].sum()//2)
    return dict(reports=n, edges=edges, classes=len(classes),
                asymmetric=int(wrong.sum()), affected=int(wrong.any(axis=1).sum()),
                normal_edges=kept, lost=edges-kept)


def folded(pattern, layers, pitch):
    """Apply the two mark changes explicitly. Swap l,r increments on the return copy."""
    sites = np.arange(2*layers)
    gap = np.minimum(sites, 2*layers-1-sites)+1
    # Representative (0,0,gap) of each tangential translation class.
    start = np.column_stack((np.zeros((2*layers, 2), int), gap))
    q = np.zeros((2, len(sites), 2, len(sites)), complex)
    addresses = {}
    for step, v, w in zip(pattern.directions, pattern.steps, pattern.rate, strict=True):
        change = np.where((sites < layers)[:, None], step, step[[0, 2, 1]])
        target = start+change
        after = target[:, 2]-target[:, 1]
        blocked = (after < 1) | (after > layers)
        j = np.where(sites < layers, after-1, 2*layers-after)
        j[blocked] = 2*layers-1-sites[blocked]
        target[blocked] = start[blocked]
        displacement = (target-start) @ repeat.BASIS
        addresses[tuple(step)] = j, displacement
        phase = np.exp(1j*(displacement[:, :2] @ pitch))
        effect = w*(np.eye(2)+np.einsum("i,ijk->jk", v, transport.AXES))/2
        q[:, sites, :, sites] += effect
        q[:, sites, :, j] -= phase[:, None, None]*effect
    for step in pattern.directions:
        j, displacement = addresses[tuple(step)]
        back, offset = addresses[tuple(-step)]
        np.testing.assert_array_equal(back[j], sites)
        np.testing.assert_allclose(offset[j]+displacement, 0., rtol=0, atol=1e-14)
    return q.reshape(2*len(sites), 2*len(sites))


def run():
    data = survey.recover()
    homes = {}
    for i, home in enumerate(data.homes):
        parent = transport.build(data, i == 0)
        centre, = np.flatnonzero(parent.reports == 5854)
        part, _ = chart.restrict(parent, centre, chart.actions(parent))
        pattern, _ = repeat.recover(data, i == 0)
        k = np.array([wall.PITCH, 0.])
        mirror = folded(pattern, slab.PERIOD, k)
        control = slab.tilted(pattern, slab.PERIOD, k, counter=True)
        ordinary = slab.tilted(pattern, slab.PERIOD, k)
        homes[home] = dict(parent=audit(parent), part=audit(part),
                           control=float(np.max(abs(mirror-control))),
                           ordinary=float(np.max(abs(mirror-ordinary))))
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
