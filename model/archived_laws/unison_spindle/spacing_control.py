"""Could the first loop prediction have hidden additional gauge updates?"""
import json
from math import ceil, sqrt

import numpy as np

from . import spacing
from .clock import HERE


def schedule(mesh):
    """All home centres fixed, seam midpoints, first loops at the opening."""
    level = np.zeros(len(mesh.pair), int)
    last = np.zeros(mesh.n, int)
    for edges in mesh.visits:
        i, j = mesh.pair[edges].T
        level[edges] = np.maximum(last[i], last[j])+1
        last[i] = last[j] = level[edges]
    step = sqrt(6)/2
    depth = int(level.max())
    # Unit time for one gauge update. The free-step reading uses p=1/9.
    return dict(depth=depth, shortest_centres=sqrt(2)+(depth-1)*step,
                loop_budget=(depth+1)*step, whole_steps=ceil((depth+1)*step))


def score(key):
    info, tape, _, receipts = spacing.receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong commitments')
    m = spacing.reader.layout(info)
    first = spacing.sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], 0, m.slot[:, 0]].astype(int)
    j = first//3 % 3-first//27
    u = spacing.reader.pulses(spacing.ports.H[m.port], (tape['lo'][0]-tape['hi'][0])/sqrt(12))
    e = np.zeros_like(u)
    _, gradient = spacing.reader.loops_and_gradient(m, u)
    predictions = []
    for k in range(24):
        e -= gradient/3
        if k == 0:
            e += j[:, None, None]*spacing.reader.Y
        u = u @ spacing.reader.drift(e)
        measured, gradient = spacing.reader.loops_and_gradient(m, u)
        predictions.append(measured)
    # Open the second report only after constructing every competing forecast.
    chi2 = ((np.asarray(predictions)-tape['rate'][1])**2).sum((1, 2))/3
    return dict(schedule=schedule(m), reference=float(chi2[0]), log_loss=((chi2-chi2[0])/2).tolist())


if __name__ == '__main__':
    result = {k: score(k) for k in json.loads((HERE/'manifest.json').read_bytes())}
    for k, v in result.items():
        n = v['schedule']['whole_steps']
        print(k, n, min(v['log_loss'][1:]), v['log_loss'][n-1])
    (HERE/'spacing_control.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
