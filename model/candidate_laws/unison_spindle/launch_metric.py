"""Determine the conditional metric of the three external complex loop meters."""
import json

import numpy as np

from ..chime import ports
from ..unison_loom import reader
from . import launch
from .clock import HERE


def external(mesh, choice, opening):
    outside = launch.depth(mesh, choice)[0]
    axes = choice['edges']
    direction = np.zeros(len(mesh.pair), int)
    for corners, ids, backwards in mesh.rings:
        for corner, edges, reverse in zip(corners, ids, backwards, strict=True):
            if corner in outside:
                direction[edges[np.isin(edges, axes)]] = np.where(reverse[np.isin(edges, axes)], -1, 1)
    sign = direction[axes]
    if not np.all(abs(sign) == 1):
        raise ArithmeticError('ambiguous outside orientation')

    def read(angles):
        pulse = opening.copy()
        pulse[axes] = angles
        trace = reader.loops_and_gradient(mesh, reader.pulses(ports.H[mesh.port], pulse))[0][outside]
        return trace[:, ::2]+1j*trace[:, 1::2]

    zero, half = read(0.), read(np.pi)
    A, B = (zero+half)/2, (zero-half)/2
    info = np.sum(abs(B)**2, axis=1)/3
    error = 0.
    for angles in [opening[axes], *choice['alternatives']]:
        mean = A+B*np.exp(1j*angles[:, None]*sign[:, None]*np.array([1, -1]))
        error = max(error, float(np.max(abs(mean-read(angles)))))
    return dict(corners=outside.tolist(), information=info.tolist(),
                doublet=abs(B[:, 1]).tolist(), error=error)


def report():
    result = {}
    for key, info, tape, _, _, choice in launch.design():
        mesh = reader.layout(info)
        opening = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
        result[key] = external(mesh, choice, opening)
    return result


if __name__ == '__main__':
    out = report()
    (HERE/'launch_metric.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    for field in ('doublet', 'information', 'error'):
        v = np.asarray([r[field] for r in out.values()])
        print(field, v.min(), v.max())
